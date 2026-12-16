"""Reproduce the frozen experiment 17 random audit on anonymous sky-cell totals."""

import hashlib
import json
import math
import random
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = 0x7459BAFD55FF7625A5F99BED73A26D78
ENDPOINTS = ("screens", "masked", "extended", "clear")
DRAWS = 1000


def require(condition):
    if not condition:
        raise ValueError("inconsistent audit ledger")


def moments(cells, N):
    n = len(cells)
    # For each endpoint, estimated population total and design variance.
    for ys in zip(*cells, strict=True):
        t = sum(ys)
        v = (
            (N - n) * N * (n * sum(y * y for y in ys) - t * t) / (n * n * (n - 1))
            if n < N
            else 0.0
        )
        yield N * t / n, v


def evaluate(groups, rng):
    truth = Counter()
    exact = Counter()
    certainty = Counter()
    sample = []
    fixed = 0
    for g in groups:
        cells = g["cells"]
        N = len(cells)
        n = N if g["census"] else min(N, max(2, math.ceil(N / 10)))
        for ys in cells:
            require(len(ys) == 4 and all(type(y) is int and y >= 0 for y in ys))
            require(ys[0] >= ys[1] and ys[0] >= ys[2] >= ys[3])
        for name, ys in zip(ENDPOINTS, zip(*cells, strict=True), strict=True):
            t = sum(ys)
            truth[name] += t
            if n == N:
                certainty[name] += t
            else:
                # Population variance uses the full census only as an external check.
                exact[name] += (
                    (N - n) * (N * sum(y * y for y in ys) - t * t) / (n * (N - 1))
                )
        if n < N:
            sample.append((cells, n))
        else:
            fixed += N
    rows = {name: [] for name in ENDPOINTS}
    for draw in range(DRAWS + 1):
        totals = certainty.copy()
        variance = Counter()
        inspected = certainty["screens"]
        for cells, n in sample:
            chosen = rng.sample(cells, n)
            inspected += sum(c[0] for c in chosen)
            for name, (t, v) in zip(
                ENDPOINTS, moments(chosen, len(cells)), strict=True
            ):
                totals[name] += t
                variance[name] += v
        if draw == 0:
            first = inspected
        for name in ENDPOINTS:
            error = totals[name] - truth[name]
            se = math.sqrt(variance[name])
            rows[name].append((error, se, abs(error) <= 1.96 * se + 1e-8))

    out = {
        "audited_screens": first,
        "certainty_cells": fixed,
        "random_cells": sum(n for _, n in sample),
        "eligible_cells": sum(len(c) for c, _ in sample),
        "estimates": {},
    }
    for name, values in rows.items():
        (err, se, covered), others = values[0], values[1:]
        out["estimates"][name] = {
            "census": truth[name],
            "first": round(truth[name] + err, 3),
            "se": round(se, 3),
            "covers": covered,
            "design_sd": round(math.sqrt(exact[name]), 3),
            "mean_error": round(sum(z[0] for z in others) / DRAWS, 3),
            "coverage": sum(z[2] for z in others) / DRAWS,
            "zero_se_misses": sum(not ok and s == 0 for e, s, ok in others),
        }
    return out


def audit():
    raw = (HERE / "cells.json").read_bytes()
    data = json.loads(raw)
    totals = Counter()
    for lane, c in data["paths"].items():
        totals.update(c)
        if not lane.startswith("other /"):
            require(
                c["screens"]
                == c.get("cpu", 0) + c.get("unlinked", 0) + c.get("pending", 0)
            )
            require(c["cpu"] == sum(x for n, x in c.items() if n.startswith("cpu_")))
            require(
                c.get("cpu_Needs review", 0)
                == c.get("lab_linked", 0) + c.get("lab_missing_or_superseded", 0)
            )
    require(totals == Counter(data["totals"]))
    rng = random.Random(SEED)
    out = {}
    for region in sorted({g["region"] for g in data["strata"]}):
        out[region] = evaluate(
            [g for g in data["strata"] if g["region"] == region], rng
        )
    for name in ENDPOINTS:
        require(
            sum(v["estimates"][name]["census"] for v in out.values()) == totals[name]
        )
    rejected = [
        name
        for name in ENDPOINTS[1:]
        if out["check"]["estimates"][name]["coverage"] < 0.93
    ]
    return {
        "input": hashlib.sha256(raw).hexdigest(),
        "regions": out,
        "coverage_failures": rejected,
    }


if __name__ == "__main__":
    print(json.dumps(audit(), sort_keys=True, indent=2))
