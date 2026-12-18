"""One fresh synthetic challenge for selective use of a later instrument."""

import argparse
import itertools
import json
import math
import secrets
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.signal import lfilter
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "joint"))

import challenge as base

require, digest, score = base.require, base.digest, base.score
QUEUES, SIZE = 1024, base.SIZE
ALPHA, MIN_NET = base.ALPHA, 32


def draw(seed, i):
    """Re-use the original independent bank design with fresh stream separation."""
    child = base.key(seed, i, "selective-v2")
    name, bank, truth, a = base.design(child, i)
    r = base.rng(child, i, "fields")
    # The proposal errors, strengths and instrument quality vary independently.
    # Neither the order of the periods nor the cadence distribution encodes class.
    nominal = min(bank, key=lambda p: abs(p - truth["period"]))
    period = nominal * (1 + r.uniform(-0.48, 0.48) * truth["width"] / 1400)
    strength = math.exp(r.uniform(math.log(3.5), math.log(24)))
    depth = min(
        0.035, strength * a["sigma"] / math.sqrt(4500 * truth["width"] / period)
    )
    mode = str(
        r.choice(["short", "noisy", "ordinary", "precise"], p=[0.15, 0.25, 0.40, 0.20])
    )
    scale = {
        "short": (1.0, 3.0),
        "noisy": (3.0, 8.0),
        "ordinary": (1.0, 2.6),
        "precise": (0.65, 1.3),
    }
    a.update(
        depth=depth,
        t_scale=r.uniform(*scale[mode]),
        mode=mode,
        dilution=r.uniform(0.08, 0.4) if r.random() < 0.20 else r.uniform(0.45, 1.15),
        shift=r.uniform(-0.4, 0.4) * truth["width"] if r.random() < 0.15 else 0.0,
        contamination=r.random() < 0.10,
        other=r.choice(bank),
        offset=r.uniform(0, 1),
        centroid_available=r.random() > 0.25,
    )
    truth.update(period=float(period), mode=mode, faint=bool(strength <= 8))
    return name, bank, truth, a, child


def exposure(child, i, survey, a):
    r = base.rng(child, i, survey + "-windows")
    if survey == "K":
        t, g, dt = base.schedule(r, survey)
        scale = a["sigma"]
    else:
        mode = a["mode"]
        dt = (10 if mode == "precise" else 30) / 1440
        count = (
            1 if mode == "short" else int(r.integers(1, 3 if mode == "precise" else 4))
        )
        years = np.sort(r.choice(6, size=count, replace=False))
        blocks = []
        for year in years:
            start = 3250 + 365.25 * year + r.uniform(0, 30)
            span = r.uniform(2, 7) if mode == "short" else r.uniform(21, 27)
            x = np.arange(0, span, dt)
            mask = (abs(x - span * r.uniform(0.4, 0.6)) > r.uniform(0.15, 0.65)) & (
                r.random(len(x)) > r.uniform(0.04, 0.16)
            )
            blocks.append(start + x[mask])
        t = np.concatenate(blocks)
        t += 0.003 * np.sin(2 * np.pi * t / 365.25)
        g = np.repeat(np.arange(count, dtype=np.int32), list(map(len, blocks)))
        scale = a["sigma"] * a["t_scale"] * math.sqrt(30 / (1440 * dt))
    e = scale * r.uniform(0.8, 1.35, int(g[-1]) + 1)[g] * r.uniform(0.85, 1.2, len(t))
    return t, g, dt, e


def signal(survey, t, dt, truth, a):
    p, w = truth["period"], truth["width"]
    epoch = a["epoch"] + (a["shift"] if survey == "T" else 0.0)
    depth = a["depth"] * (a["dilution"] if survey == "T" else 1.0)
    return depth * base.eclipse(t, p, epoch, w, a["ingress"], dt)


def design(seed, i):
    name, bank, truth, a, child = draw(seed, i)
    t, _, dt, e = exposure(child, i, "T", a)
    # Oracle diagnostic for classification after the forecast is sealed.
    # Even a noise-free known template can be missed by a short observation.
    z2 = np.sum((signal("T", t, dt, truth, a) / e) ** 2)
    truth.update(weak=bool(z2 < 9.0), missed=bool(z2 == 0.0))
    return name, bank, truth, a


def instrument(child, i, survey, truth, a):
    t, g, dt, e = exposure(child, i, survey, a)
    r = base.rng(child, i, survey + "-noise")
    n = len(t)
    # Locally correlated noise and independent scale errors per visit.
    rho = math.exp(-dt / r.uniform(0.035, 0.30))
    red = np.empty(n)
    edges = np.r_[0, 1 + np.flatnonzero(np.diff(t) > 5 * dt), n]
    for start, end in itertools.pairwise(edges):
        z = r.normal(size=end - start)
        z[1:] *= math.sqrt(1 - rho**2)
        red[start:end] = lfilter([1.0], [1.0, -rho], z)
    y = e * (
        r.normal(size=n) * r.uniform(0.85, 1.25, int(g[-1]) + 1)[g]
        + r.uniform(0.07, 0.45) * red
        + r.normal(0, 0.55, int(g[-1]) + 1)[g]
    )
    y += (
        a["sigma"]
        * a["stellar_amp"]
        * np.sin(2 * np.pi * t / a["stellar_period"] + a["stellar_phase"])
    )
    for _ in range(r.poisson(1.8)):
        y += (
            np.median(e)
            * r.uniform(-4, 4)
            * np.exp(-0.5 * ((t - r.choice(t)) / r.uniform(0.01, 0.11)) ** 2)
        )
    kind = truth["kind"]
    p, w = truth["period"], truth["width"]
    dip = signal(survey, t, dt, truth, a)
    dx, dy = r.normal(size=(2, n))
    if kind in ("target", "binary", "blend") or (kind == "artifact" and survey == "K"):
        if kind == "blend":
            if survey == "T":
                dip *= r.uniform(0.08, 3.5)
            move = dip / e * r.uniform(0.09, 1.2)
            dx += move * math.cos(a["direction"])
            dy += move * math.sin(a["direction"])
        y -= dip
        if kind == "binary":
            h = a["epoch"] + p * a["secondary_phase"]
            ratio = a["binary_ratio"] * (
                1.0 if survey == "K" else a["dilution"] * r.uniform(0.35, 1.4)
            )
            y -= a["depth"] * ratio * base.eclipse(t, p, h, 0.85 * w, 0.38, dt)
    elif kind == "wave":
        y -= a["depth"] * 0.6 * np.cos(2 * np.pi * (t - a["epoch"]) / p)
    if survey == "T" and a["contamination"]:
        # A second periodic source affects every class with equal probability.
        q = a["other"]
        y -= (
            a["depth"]
            * r.uniform(0.4, 2.0)
            * base.eclipse(t, q, q * a["offset"], w, 0.3, dt)
        )
    if not a["centroid_available"]:
        dx = dy = None
    return survey, t, y, e, g, dx, dy


def hosts(seed):
    for i in range(QUEUES * SIZE):
        name, bank, truth, a, child = draw(seed, i)
        series = [instrument(child, i, s, truth, a) for s in ("K", "T")]
        yield name, series, bank, truth


def power(win=0.08, loss=0.04):
    d = np.arange(QUEUES + 1)
    need = np.maximum(1 + binom.ppf(1 - ALPHA, d, 0.5), (d + MIN_NET + 1) // 2)
    return float(
        binom.pmf(d, QUEUES, win + loss) @ binom.sf(need - 1, d, win / (win + loss))
    )


def evaluate(seed, predictions):
    require(
        isinstance(predictions, dict) and len(predictions) == QUEUES * SIZE,
        "cohort size",
    )
    methods = ("single", "joint")
    labels = (
        "nominations",
        "unused",
        "correct",
        "false_reviews",
        "control_reviews",
        "wrong_clock",
        "null",
        "blend",
        "binary",
        "artifact",
        "wave",
        "target_nominations_correct",
        "weak_correct",
        "missed_correct",
        "faint_correct",
    )
    counts = {key: Counter(dict.fromkeys(labels, 0)) for key in methods}
    cohorts = Counter()
    paired = Counter(dict.fromkeys(("wins", "losses", "both", "neither"), 0))
    for group in range(QUEUES):
        queue = [[], []]
        for i in range(group * SIZE, (group + 1) * SIZE):
            name, _, truth, _ = design(seed, i)
            require(name in predictions, "missing host")
            choices = predictions[name]
            require(type(choices) is list and len(choices) == 2, "two arms")
            kind = truth["kind"]
            cohorts[kind] += 1
            if kind == "target":
                for label in ("weak", "missed", "faint"):
                    cohorts[label] += int(truth[label])
            for j, choice in enumerate(choices):
                require(type(choice) is list and len(choice) == 2, "forecast format")
                period, rank = choice
                require(
                    base.finite(rank)
                    and (period is None or base.finite(period) and period > 0),
                    "invalid forecast",
                )
                if period is None:
                    continue
                c = counts[methods[j]]
                c["nominations"] += 1
                correct = score(truth, period)
                if correct:
                    c["target_nominations_correct"] += 1
                    for label in ("weak", "missed", "faint"):
                        c[label + "_correct"] += int(truth[label])
                queue[j].append((-rank, name, kind, correct))
        hits = []
        for method, items in zip(methods, queue):
            c = counts[method]
            if items:
                _, _, kind, ok = min(items)
                c[
                    "correct" if ok else ("wrong_clock" if kind == "target" else kind)
                ] += 1
                c["false_reviews"] += int(not ok)
                c["control_reviews"] += int(kind != "target")
            else:
                ok = False
                c["unused"] += 1
            hits.append(ok)
        paired[
            ("neither", "wins", "losses", "both")[2 * int(hits[0]) + int(hits[1])]
        ] += 1
    w, l = paired["wins"], paired["losses"]
    p = float(binom.sf(w - 1, w + l, 0.5))
    single, joint = counts["single"], counts["joint"]
    gates = {"paired": p <= ALPHA, "minimum_net": w - l >= MIN_NET}
    for label in ("false_reviews", "control_reviews", "wrong_clock", "unused"):
        gates[label] = joint[label] <= single[label]
    for label in ("weak_correct", "faint_correct", "target_nominations_correct"):
        gates[label] = joint[label] >= single[label]
    return {
        "simulated": True,
        "promoted": False,
        "queues": QUEUES,
        "per_queue": SIZE,
        "counts": counts,
        "cohorts": cohorts,
        "paired": paired,
        "net": w - l,
        "exact_one_sided": p,
        "planning_power_primary": power(),
        "gates": gates,
        "simulation_pass": all(gates.values()),
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="mode", required=True)
    prepare = sub.add_parser("prepare")
    prepare.add_argument("work", type=Path)
    judge = sub.add_parser("score")
    judge.add_argument("work", type=Path)
    judge.add_argument("predictions", type=Path)
    judge.add_argument("--sha256", required=True)
    judge.add_argument("--seed-hash", required=True)
    args = cli.parse_args()
    if args.mode == "prepare":
        args.work.mkdir(mode=0o700, parents=True, exist_ok=True)
        require(args.work.stat().st_mode & 0o077 == 0, "private directory required")
        seed = secrets.token_bytes(32)
        with (args.work / "seed").open("xb") as f:
            f.write(seed)
        print(digest(seed))
        return
    seed = (args.work / "seed").read_bytes()
    require(digest(seed) == args.seed_hash, "changed seed")
    raw = args.predictions.read_bytes()
    require(digest(raw) == args.sha256, "changed predictions")
    result = evaluate(seed, json.loads(raw, object_pairs_hook=base.distinct))
    result.update(seed_sha256=args.seed_hash, predictions_sha256=args.sha256)
    print(json.dumps(result, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
