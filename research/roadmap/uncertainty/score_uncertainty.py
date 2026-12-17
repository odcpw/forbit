"""One frozen search, the three existing challenges and three uncertainty diagnostics."""

import argparse
import hashlib
import io
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT), str(ROOT.parent / "rivals"), str(ROOT.parent / "lattice")]
import score_rivals
from study import LOCK, bind, check

NEW = ("ephemeris", "coverage", "physical")
TESTS = score_rivals.TESTS + NEW


def measure(job):
    token, prediction, cost = score_rivals.measure(job)
    if prediction is None:
        return token, None, None
    start = time.perf_counter()
    prior = prediction["rivals"]
    if prior:
        import coverage_guard
        import ephemeris
        import physical_fit

        raw = (job[0] / (token + ".npz")).read_bytes()
        if hashlib.sha256(raw).hexdigest() != job[2]:
            raise ValueError("changed input")
        _, t, depth, q = score_rivals.experiment.inputs(io.BytesIO(raw))
        for a in (t, depth, q):
            a.flags.writeable = False
        j = prediction["winners"][1]
        args = (
            t,
            depth,
            q,
            prediction["refits"][j],
            prediction["outcomes"][str(j)]["fit"],
        )
        before = json.dumps(prediction, sort_keys=True)
        new = (
            ephemeris.assess(*args),
            coverage_guard.assess(*args),
            physical_fit.assess(*args, prior),
        )
        if before != json.dumps(prediction, sort_keys=True):
            raise ValueError("changed incumbent")
        if any(type(item["hold"]) is not bool for item in new):
            raise TypeError("nonboolean decision")
        json.dumps(new, allow_nan=False)
        prior.update(zip(NEW, new, strict=True))
    cost.append(time.perf_counter() - start)
    return token, prediction, cost


def run(packet, station):
    import numpy as np

    lock = check(station)
    sys.path.insert(0, str(station / "station"))
    tasks = bind.read(packet / "tasks.json")
    receipt = bind.read(packet / "receipt.json")
    if (
        receipt["lock"] != bind.sha(LOCK)
        or receipt["tasks"] != bind.sha(packet / "tasks.json")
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
    if out.keys() != tasks.keys() or not costs:
        raise ValueError("incomplete run")
    labels = (
        "search_wall",
        "both_selectors_wall",
        "both_selectors_cpu",
        "checks_wall",
        "rivals_wall",
        "uncertainty_wall",
    )
    bind.write(packet / "forecasts.json", out)
    bind.write(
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
        k: bind.sha(packet / k) for k in ("forecasts.json", "cost.json", "receipt.json")
    }
    print(
        json.dumps(
            dict(hashes, cards=score_rivals.forecast_digest(out, tasks)), indent=2
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("packet", type=Path)
    parser.add_argument("station", type=Path)
    args = parser.parse_args()
    run(args.packet.resolve(), args.station.resolve())
