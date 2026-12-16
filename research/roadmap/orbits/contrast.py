"""Fixed-geometry aliases with continuous common depth. Run in isolation with -BI."""

import json
import math
import sys
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import study


def info(a, b):
    return a * b / (a + b) if a + b else 0


def smallest(even, odd, k):
    """Each block contains at most one parity. Zero padding allows unused budget."""
    e = sorted(even, reverse=True)
    o = sorted(odd, reverse=True)
    return min(info(sum(e[i:]), sum(o[k - i :])) for i in range(k + 1))


def exhaustive():
    # Independent enumeration over small examples, including ties and absent parity.
    trials = 0
    for weights in product((0, 1, 2, -1, -2), repeat=4):
        p = [Fraction(x) for x in weights if x > 0]
        s = [Fraction(-x) for x in weights if x < 0]
        for k in range(5):
            best = None
            for cut in combinations(range(4), k):
                a = sum(max(x, 0) for i, x in enumerate(weights) if i not in cut)
                b = sum(max(-x, 0) for i, x in enumerate(weights) if i not in cut)
                t = Fraction(a, a + b) if a + b else Fraction(0)
                value = a * (1 - t) ** 2 + b * t**2
                best = value if best is None else min(best, value)
            if best != smallest(p, s, k):
                raise ValueError("deletion mismatch")
            trials += 1
    return trials


def blocks(t, clock):
    x = study.profile(t, clock) / 400
    m = x.reshape(-1, 12)
    cycles = np.rint((t - clock[1]) / clock[0])
    return (m * m).sum(axis=1), len(set(cycles[x > 0]))


def experiment():
    checks = exhaustive()
    rows = study.ledger(
        "trial/decisions.jsonl",
        "63e154ba64ba1d376431b1d86bcad3b8914e1db933dcb63ce3544b9b25d55254",
    )
    rng = np.random.Generator(np.random.PCG64(1805))
    study.panel(np.array([x[0] for x, _ in rows]), rng)
    tab = []
    bins = 0
    for label, _ in rows:
        truth = label[2]
        grid, _ = study.readout(rng, truth)
        t = grid[1]  # zero shift on the same observation window
        bins += len(t)
        p, h, w = truth[0]
        a, even = blocks(t, (p, h, w))
        b, odd = blocks(t, (p, h + p / 2, w))
        if np.any((a > 0) & (b > 0)) or np.any(
            np.diff(t.reshape(-1, 12), axis=1) > study.DT + 1e-10
        ):
            raise ValueError("invalid block partition")
        x = list(map(float, a[a > 0]))
        y = list(map(float, b[b > 0]))
        scores = [smallest(x, y, k) for k in (0, 2, 4)]
        # Check untrimmed profile by projecting on a free common depth.
        u = study.profile(t, (p, h, w)) / 400
        v = study.profile(t, (p, h + p / 2, w)) / 400
        X = (u + v)[:, None]
        slope = np.linalg.lstsq(X, u, rcond=None)[0]
        residual = u - X @ slope
        if not math.isclose(float(residual @ residual), scores[0], abs_tol=1e-9):
            raise ValueError("profile mismatch")
        if not 0 <= scores[2] <= scores[1] + 1e-10 or scores[1] > scores[0] + 1e-10:
            raise ValueError("deletion increased separation")
        tab.append([min(even, odd), *scores])
    arr = np.asarray(tab)
    out = []
    for j, bad in enumerate((0, 1, 2)):
        energy = arr[:, j + 1]
        count = arr[:, 0] > 2 * bad
        for depth in (0, 100, 200):
            separation = depth * np.sqrt(energy) / 150
            # Simple-vs-simple equal priors, midpoint decision for the closest pair.
            risk = np.array([math.erfc(d / math.sqrt(8)) / 2 for d in separation])
            out.append(
                {
                    "bad_per_model": bad,
                    "contrast_ppm": depth,
                    "count_rule": int(count.sum()),
                    "nonzero": int((separation > 0).sum()),
                    "median_distance": round(float(np.median(separation)), 5),
                    "oracle_error_above_5pct": int((risk > 0.05).sum()),
                    "count_pass_but_above_5pct": int((count & (risk > 0.05)).sum()),
                }
            )
    return {
        "exhaustive_instances": checks,
        "hosts": len(rows),
        "bins": bins,
        "simulated": True,
        "cases": out,
    }


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, sort_keys=True))
