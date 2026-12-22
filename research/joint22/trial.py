"""Blind fractional-loss injections into real TESS pixels. No live archive writes."""

import argparse
import itertools
import json
import secrets
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "separation")]
import detector as old
import joint
from fields import PIXELS, N, c, exposure, native, require, scene

SCENES = ("resolved", "split")


def plan(seed):
    """Balanced allocation by field. Both scenes share the same injection clocks."""
    rng = c.base.rng(seed, 0, "physical-blocks")
    cells = list(
        itertools.product(
            ("target", "target", "neighbor", "null"),
            (True, False),
            ("steady", "binary", "smooth", "alias"),
        )
    )
    require(N % len(cells) == 0, "incomplete blocks")
    labels = cells * (N // len(cells))
    return [labels[i] for i in rng.permutation(N)]


def design(seed, i, cell):
    kind, faint, mode = cell
    rng = c.base.rng(seed, i, "physical-clock")

    def logdraw(lo, hi):
        return np.exp(rng.uniform(np.log(lo), np.log(hi)))

    p = float(logdraw(1.4, 6))
    q = (
        p / rng.integers(1, 5) * rng.uniform(0.99, 1.01)
        if mode == "alias"
        else logdraw(0.4, 4)
    )
    width = float(rng.uniform(0.073, 0.13) * p ** (1 / 3))
    return {
        "id": c.base.key(seed, i, "public-id").hex()[:32],
        "kind": kind,
        "mode": mode,
        "faint": faint,
        "period": p,
        "epoch": rng.uniform(0, p),
        "width": width,
        "ingress": rng.uniform(0.09, 0.4),
        "depth": logdraw(0.0005, 0.003) if faint else logdraw(0.003, 0.02),
        "other": q,
        "zero": rng.uniform(0, q),
        "amp": logdraw(0.015, 0.12),
        "theta": rng.uniform(0, 2 * np.pi),
        "distance": rng.uniform(0.5, 1.2),
        "sigma": rng.uniform(0.64, 0.84),
    }


def split(xy, flux, params):
    """Repartition one measured peak into a virtual close pair at fixed total light."""
    delta = params["distance"] * np.array(
        [np.cos(params["theta"]), np.sin(params["theta"])]
    )
    positions = xy[0] + np.array([-delta, delta]) / 2
    kernel = old.response(PIXELS, positions, params["sigma"])
    kernel = np.maximum(kernel, 1e-30)
    share = kernel / kernel.sum(axis=1, keepdims=True)
    return positions, share * flux[:, 0, None]


def inject(t, cube, dt, profiles, label):
    """Original pixel residuals and shot noise stay in place. Subtract light once."""
    p, w = label["period"], label["width"]
    loss = np.zeros((len(t), 2))
    q, zero, amp = label["other"], label["zero"], label["amp"]
    if label["mode"] in ("binary", "alias"):
        loss[:, 1] = amp * (
            c.base.eclipse(t, q, zero, q * 0.11, 0.23, dt)
            + 0.55 * c.base.eclipse(t, q, zero + 0.48 * q, q * 0.09, 0.25, dt)
        )
    elif label["mode"] == "smooth":
        x = 2 * np.pi * (t - zero) / q
        loss[:, 1] = amp * (1 + np.cos(x)) / 2
    if label["kind"] != "null":
        source = int(label["kind"] == "neighbor")
        loss[:, source] += label["depth"] * c.base.eclipse(
            t, p, label["epoch"], w, label["ingress"], dt
        )
    return cube - (loss @ profiles.T).reshape(cube.shape)


def one(job):
    root, key, seed, i, cell = job
    t, y, e, dt, sector = exposure(root, key)
    xy, flux = scene(np.median(y, 0), np.median(e, 0))
    label = design(seed, i, cell)
    p, w = label["period"], label["width"]
    predictions = {}
    for group, (coordinates, profiles) in zip(
        SCENES, ((xy, flux), split(xy, flux, label)), strict=True
    ):
        x = inject(t, y, dt, profiles, label)
        predictions[group] = joint.predict(t, x, e, coordinates, p, w)
    return label["id"], sector, len(t), predictions


def comparison(seed, rows, group):
    targets = Counter()
    outcomes = {
        k: Counter(
            dict.fromkeys(
                (
                    "correct",
                    "wrong_phase",
                    "null",
                    "neighbor",
                    "silent",
                    "shallow_correct",
                ),
                0,
            )
        )
        for k in joint.ARMS
    }
    flags = {k: [] for k in joint.ARMS}
    for i, ((name, sector, n, result), cell) in enumerate(
        zip(rows, plan(seed), strict=True)
    ):
        label = design(seed, i, cell)
        require(
            name == label["id"] and sector in (15, 26) and n >= 850,
            "changed field order or sample",
        )
        require(
            set(result) == set(SCENES) and set(result[group]) == set(joint.ARMS),
            "missing arm",
        )
        targets[label["kind"]] += 1
        for arm, epoch in result[group].items():
            require(
                epoch is None
                or (type(epoch) is float and 0 <= epoch < label["period"]),
                "invalid phase",
            )
            outcome = c.outcome(label, epoch)
            outcomes[arm][outcome] += 1
            flags[arm].append(outcome == "correct")
            if outcome == "correct":
                outcomes[arm][label["mode"] + "_correct"] += 1
                if label["faint"]:
                    outcomes[arm]["shallow_correct"] += 1
    require(
        targets == {"target": N // 2, "neighbor": N // 4, "null": N // 4},
        "bad allocation",
    )
    contrasts = {}
    for arm in joint.ARMS[:-1]:
        delta = np.subtract(flags["joint"], flags[arm], dtype=int)
        wins, losses = int(sum(delta == 1)), int(sum(delta == -1))
        p = float(binom.sf(wins - 1, wins + losses, 0.5)) if wins + losses else 1.0
        other, trial = outcomes[arm], outcomes["joint"]
        gates = {
            "gain": wins - losses >= 8,
            "paired": p <= 0.01,
            "shallow": trial["shallow_correct"] >= other["shallow_correct"],
            **{k: trial[k] <= other[k] for k in ("null", "neighbor", "wrong_phase")},
        }
        contrasts[arm] = {
            "wins": wins,
            "losses": losses,
            "p": p,
            "gates": gates,
            "passed": all(gates.values()),
        }
    return {
        "counts": outcomes,
        "joint_vs": contrasts,
        "passed": all(v["passed"] for v in contrasts.values()),
    }


def check():
    """Synthetic identity check independent of trial RNG, data and phase decisions."""
    rng = np.random.default_rng(101)
    h = np.linalg.qr(rng.normal(size=(31, 4)))[0]
    u, v = np.array([1.0, 0]), np.array([0.9, np.sqrt(1 - 0.9**2)])
    # Dense vectorized regression for one tiny template, then compare the factors.
    data = rng.normal(size=(31, 2))
    b = rng.normal(size=31)
    block = np.kron(h, v[:, None])

    def residual(z):
        return z - block @ (block.T @ z)

    signals = joint.projections(data @ u, data @ v, u @ v, h)
    for star, signal in zip((u, v), signals, strict=True):
        template = residual(np.kron(b, star))
        np.testing.assert_allclose(
            [b @ signal, b @ b - (star @ v) ** 2 * np.linalg.norm(h.T @ b) ** 2],
            [data.ravel() @ template, template @ template],
            atol=1e-10,
        )
    # One easy hidden phase and an identically positioned neighbour control.
    t = np.arange(1100) / 48
    xy = np.array([[3.8, 4.2], [5.0, 4.0]])
    error = np.ones((len(t), 9, 9))
    flux = old.response(PIXELS, xy) * 5000
    blank = rng.normal(size=error.shape)
    for kind in ("target", "neighbor", "null"):
        params = {
            "kind": kind,
            "period": 3.0,
            "width": 0.16,
            "epoch": 1.25,
            "depth": 0.01,
            "ingress": 0.2,
            "other": 2.2,
            "zero": 0.5,
            "amp": 0.03,
            "mode": "smooth",
        }
        y = inject(t, blank, 1 / 48, flux, params)
        got = joint.predict(t, y, error, xy, 3.0, 0.16)["joint"]
        require(
            c.outcome(params, got) == ("correct" if kind == "target" else "silent"),
            "smoke failed",
        )
    print("Dense projection, target phase and negative controls passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("check", "prepare", "predict", "score"))
    parser.add_argument("folder", type=Path, nargs="?")
    parser.add_argument("--workers", type=int, choices=range(1, 7), default=4)
    a = parser.parse_args()
    if a.mode == "check":
        return check()
    if a.mode == "prepare":
        roster = (a.folder / "roster.json").read_bytes()
        keys = json.loads(roster)
        require(len(keys) == len(set(keys)) == N, "bad roster")
        seed = secrets.token_bytes(32)
        with (a.folder / "seed").open("xb") as f:
            f.write(seed)
        print(c.base.digest(roster), "roster")
        print(c.base.digest(seed), "seed")
        return
    locks = c.base.distinct(
        [
            (tag, h)
            for h, tag in (
                line.split()
                for line in (HERE / "seals.sha256").read_text().splitlines()
            )
        ]
    )

    def verify(raw, tag):
        require(c.base.digest(raw) == locks[tag], "changed " + tag)
        return raw

    seed = verify(
        sys.stdin.buffer.read(32)
        if a.mode == "predict"
        else bytes.fromhex((HERE / "retired.hex").read_text()),
        "seed",
    )
    earlier = (HERE.parent / "separation/seals.sha256").read_text()
    require(len(seed) == 32 and c.base.digest(seed) not in earlier, "repeated seed")
    if a.mode == "predict":
        keys = json.loads(verify(native(a.folder), "roster"))
        require(len(keys) == len(set(keys)) == N, "invalid keys")
        tasks = [
            (a.folder, k, seed, i, cell)
            for i, (k, cell) in enumerate(zip(keys, plan(seed), strict=True))
        ]
        with ProcessPoolExecutor(a.workers) as pool:
            print(
                json.dumps(
                    list(pool.map(one, tasks)),
                    separators=(",", ":"),
                    sort_keys=True,
                    allow_nan=False,
                )
            )
    else:
        raw = verify((HERE / "predictions.json").read_bytes(), "predictions")
        rows = json.loads(raw, object_pairs_hook=c.base.distinct)
        require(len(rows) == N, "missing predictions")
        reports = {k: comparison(seed, rows, k) for k in SCENES}
        result = {
            "fields": N,
            "sectors": Counter(x[1] for x in rows),
            "scenes": reports,
            "passed": all(row["passed"] for row in reports.values()),
            "promoted": False,
        }
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
