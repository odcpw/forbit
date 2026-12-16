"""Reproduce the all-bin forecast comparison using public clocks and synthetic readouts."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp, ndtr

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parents[1]
sys.path.insert(0, str(RESEARCH / "round-nine/trial"))
from results import EMPTY, hit

DT = 1 / 48
TIME = 57 + (np.arange(26 * 48) + 0.5) * DT
SHIFT = np.array([-1, 0, 1])[:, None] / 32
WEIGHT = np.array([0.25, 0.5, 0.25])
SCORES = ["brier", "independent", "joint"]
PAIRS = ["pair", "drift", "short", "damage1", "damage2"]
CONTROLS = ["empty", "single", "alias"]


def ledger(name, sha):
    data = (RESEARCH / "round-ten" / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != sha:
        raise ValueError(f"Changed input {name}")
    return list(map(json.loads, data.splitlines()))


def profile(t, clock, exposure=DT):
    """Integrated box. Width and exposure together span less than a period."""
    p, h, w = clock
    if not 0 < w < p - exposure:
        raise ValueError("Unsupported duration")
    phase = (t - h + p / 2) % p - p / 2
    overlap = np.minimum(phase + exposure / 2, w / 2) - np.maximum(
        phase - exposure / 2, -w / 2
    )
    return 400 * np.maximum(0, overlap) / exposure


def half(clock):
    p, h, w = clock
    return p / 2, h, w


def response(depth):
    return ndtr((depth - 300) / 150)


def readout(rng, truth):
    keep = np.repeat(rng.random(len(TIME) // 12) >= 0.1, 12)
    t = TIME[keep & ((TIME < 69) | (TIME >= 71))]
    grid = t - SHIFT
    a, b = truth
    p, h, w = a
    twin = profile(grid, a) + profile(grid, (p, h + p / 2, w))
    if np.max(np.abs(twin - profile(grid, half(a)))) > 1e-8:
        raise ValueError("Equal eclipses became distinguishable")
    x = grid[rng.choice(3, p=WEIGHT)]
    primary = profile(x, a)
    pair = primary + profile(x, b)
    slope = 2 * (90 / 1440) / 26
    drift = sum(profile(x - slope * (t - 70), c, DT * (1 - slope)) for c in truth)
    short = sum(profile(x, (p, h, w / 2)) for p, h, w in truth)
    blocks = pair.reshape(-1, 12)
    damage = blocks.copy()
    depths = [pair, drift, short]
    for idx in np.argsort(-(blocks**2).sum(axis=1), kind="stable")[:2]:
        damage[idx] = 0
        depths.append(damage.flatten())
    depths.extend([np.zeros_like(x), primary, profile(x, half(a))])
    y = rng.random(len(t)) < response(np.stack(depths))
    return grid, y.astype(float)


def log_likelihood(q, y):
    """Whole-visit conditional log likelihood by state and simulation."""
    log0 = np.log1p(-q)
    return log0.sum(axis=1, keepdims=True) + (np.log(q) - log0) @ y.T


def losses(depth, y):
    """Each model has three offset states. Sum over state after multiplying bins."""
    q = response(depth)
    weight = np.tile(WEIGHT, len(q) // 3) / (len(q) // 3)
    p = (weight @ q)[None, :]
    brier = np.mean((y - p) ** 2, axis=1)
    independent = -log_likelihood(p, y)[0] / y.shape[1]
    joint = -logsumexp(np.log(weight[:, None]) + log_likelihood(q, y), axis=0)
    return np.column_stack((brier, independent, joint / y.shape[1]))


def forecast(grid, clocks, y):
    empty = np.zeros_like(grid)
    if not clocks:
        return np.stack([losses(empty, y)] * 2)
    a, b = (profile(grid, c) for c in clocks)
    aliases = [profile(grid, half(c)) for c in clocks]
    rival = np.vstack([empty, a, b, *aliases])
    return np.stack([losses(a + b, y), losses(rival, y)])


def panel(groups, rng):
    # Negative indices pick the three control rows at the end of each readout.
    scene = np.zeros(len(groups), dtype=int)
    for g in np.unique(groups):
        ix = rng.permutation(np.flatnonzero(groups == g))
        scene[ix[:75]] = np.repeat([-3, -2, -1], 25)
    return scene


def decisions(margin, scene, hit_pair, groups):
    chosen = np.zeros(len(scene), dtype=bool)
    chosen[np.argsort(-np.abs(margin), kind="stable")[:525]] = True
    if np.any(margin[chosen] == 0):
        raise ValueError("Insufficient decisions")
    pair = scene >= 0
    yes = chosen & (margin > 0)
    no = chosen & (margin < 0)
    wrong_clock = yes & pair & ~hit_pair
    reject = no & pair
    false = yes & ~pair
    good = (yes & pair & hit_pair) | (no & ~pair)
    return {
        "correct": int(good.sum()),
        "correct_pairs": int((good & pair).sum()),
        "wrong_clock": int(wrong_clock.sum()),
        "rejected_pair": int(reject.sum()),
        "controls_decided": {
            k: int(np.count_nonzero(chosen & (scene == i)))
            for i, k in enumerate(CONTROLS, -3)
        },
        "false_second": {
            k: int(np.count_nonzero(false & (scene == i)))
            for i, k in enumerate(CONTROLS, -3)
        },
        "by_group_decided_correct": [
            [int(chosen[groups == g].sum()), int(good[groups == g].sum())]
            for g in np.unique(groups)
        ],
    }


def contrast(values, groups):
    means = np.stack([values[groups == g].mean(axis=0) for g in np.unique(groups)])
    return {
        "mean": means.mean(axis=0).round(10).tolist(),
        "groups": means.round(10).tolist(),
    }


def study():
    rows = ledger(
        "trial/decisions.jsonl",
        "63e154ba64ba1d376431b1d86bcad3b8914e1db933dcb63ce3544b9b25d55254",
    )
    updates = ledger(
        "seasons/timing.jsonl",
        "df42c7d2422707c821a0a7f14eba061ed8f648b1f6d01b473c0ad39d23b3ae8a",
    )
    rng = np.random.Generator(np.random.PCG64(1805))
    groups = np.array([label[0] for label, _ in rows])
    scene = panel(groups, rng)
    correct, counts, scores = [], [], []
    proposed = controls = 0
    for (label, events), changes in zip(rows, updates, strict=True):
        truth = label[2]
        raw = events[0][0]
        refit = [
            c if u is None else [*u, c[2]] for c, u in zip(raw, changes[0], strict=True)
        ]
        proposed += bool(raw)
        controls += any(c[0] != EMPTY for c in events[1:])
        correct.append([hit(c, truth) for c in [raw, refit]])
        grid, y = readout(rng, truth)
        counts.append(len(grid[0]))
        scores.append([forecast(grid, c, y) for c in [raw, refit]])
    # host × raw/refit × pair/rival × scenario × score
    loss = np.array(scores)
    correct = np.array(correct)
    if not np.isfinite(loss).all():
        raise ValueError("Non-finite score")
    pair, rival = loss[:, 1, 0], loss[:, 1, 1]
    report = {
        "production_eligible": False,
        "simulated_readouts": True,
        "groups": np.unique(groups).tolist(),
        "hosts": len(rows),
        "bins_per_scene": sum(counts),
        "early_proposals": proposed,
        "correct_pairs_raw_refit": correct.sum(axis=0).tolist(),
        "original_control_alerts": controls,
        "scores": SCORES,
        "losses": {},
        "balanced_decisions": {},
    }
    for j, name in enumerate(PAIRS + CONTROLS):
        report["losses"][name] = {
            "pair_refit": pair[:, j].mean(axis=0).round(10).tolist(),
            "pair_refit_minus_raw": contrast(pair[:, j] - loss[:, 0, 0, j], groups),
            "pair_joint_minus_independent": contrast(
                pair[:, j, 2] - pair[:, j, 1], groups
            ),
            "rival_joint_minus_independent": contrast(
                rival[:, j, 2] - rival[:, j, 1], groups
            ),
        }
        if name in PAIRS:
            labels = np.where(scene < 0, scene, j)
            delta = (rival - pair)[np.arange(len(rows)), labels]
            report["balanced_decisions"][name] = {
                s: decisions(delta[:, k], labels, correct[:, 1], groups)
                for k, s in enumerate(SCORES)
            }
    return report


if __name__ == "__main__":
    report = study()
    if len(sys.argv) == 2 and sys.argv[1] == "--print":
        print(json.dumps(report, indent=1))
    elif len(sys.argv) == 1:
        if report != json.loads((HERE / "results.json").read_text()):
            raise SystemExit("Replay differs from published scores")
        print(
            "Verified all-bin and joint synthetic readouts on", report["hosts"], "hosts"
        )
    else:
        raise SystemExit("study.py [--print]")
