"""Score one anonymous observation at a time with the locked 05/17 search."""

import argparse
import hashlib
import io
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "lattice")]
import cards
import experiment
from bind import LOCK, check, read, sha, write

TESTS = ("short", "parity", "background")


def challenge(path, prediction, expected):
    import noiseguard
    import parity
    import shortguard

    j = prediction["winners"][1]
    decision = prediction["outcomes"][str(j)]
    fit = decision["fit"]
    if decision["flags"] or not fit or not fit["extra"]:
        return {}
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("changed photometry on second pass")
    _, t, depth, q = experiment.inputs(io.BytesIO(raw))
    for a in (t, depth, q):
        a.flags.writeable = False
    trial = prediction["refits"][j]
    modules = (shortguard, parity, noiseguard)
    result = {
        k: module.assess(t, depth, q, trial, fit)
        for k, module in zip(TESTS, modules, strict=True)
    }
    if not all(type(info["hold"]) is bool for info in result.values()):
        raise TypeError("nonboolean decision")
    json.dumps(result, allow_nan=False)
    return result


def measure(job):
    token, (p, cost) = experiment.score_one(job)
    if p is not None:
        start = time.perf_counter()
        p["rivals"] = challenge(job[0] / (token + ".npz"), p, job[2])
        cost.append(time.perf_counter() - start)
    return token, p, cost


def forecast_digest(out, tasks):
    rows = []
    for i, k in enumerate(sorted(tasks)):
        p = out[k]
        c = cards.card(p, i, tasks[k] is not None)
        if p is not None:
            c["rivals"] = p["rivals"]
        rows.append(c)
    return cards.digest(rows)


def run(packet, station):
    lock = check(station)
    sys.path.insert(0, str(station / "station"))
    receipt = read(packet / "receipt.json")
    tasks = read(packet / "tasks.json")
    if (
        receipt["lock"] != sha(LOCK)
        or receipt["tasks"] != sha(packet / "tasks.json")
        or len(tasks) != lock["slots"]
    ):
        raise ValueError("uncommitted packet")
    out = {}
    costs = []
    start = time.perf_counter()
    with ProcessPoolExecutor(2, mp_context=get_context("spawn")) as pool:
        jobs = ((packet, k, h) for k, h in sorted(tasks.items()))
        for i, (token, p, cost) in enumerate(pool.map(measure, jobs), 1):
            out[token] = p
            if cost is not None:
                costs.append(cost)
            if i % 128 == 0:
                print("Scored", i, file=sys.stderr, flush=True)
    elapsed = time.perf_counter() - start
    check(station)
    if out.keys() != tasks.keys():
        raise ValueError("forecast membership")
    write(packet / "forecasts.json", out)
    labels = (
        "search_wall",
        "both_selectors_wall",
        "both_selectors_cpu",
        "checks_wall",
        "rivals_wall",
    )
    write(
        packet / "cost.json",
        {
            "elapsed": elapsed,
            "measured": len(costs),
            "sum_seconds": dict(
                zip(labels, np.sum(costs, axis=0).tolist(), strict=True)
            ),
            "median_seconds": dict(
                zip(labels, np.median(costs, axis=0).tolist(), strict=True)
            ),
        },
    )
    hashes = {
        k: sha(packet / k) for k in ("forecasts.json", "cost.json", "receipt.json")
    }
    print(json.dumps(dict(hashes, cards=forecast_digest(out, tasks)), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("packet", type=Path)
    parser.add_argument("station", type=Path)
    args = parser.parse_args()
    run(args.packet.resolve(), args.station.resolve())
