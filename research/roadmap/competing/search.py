"""Blind comparison of two choices on the same six CUDA/Astropy proposals."""

import argparse
import json
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "joint17")]
from freeze import LOCK, check, read, sha, write
from model import diagnose
from selector import choose

FIELDS = ("t", "y", "e", "sap", "q")


def inputs(path):
    import gpu

    with np.load(path, allow_pickle=False) as data:
        if sorted(data.files) != sorted(FIELDS):
            raise ValueError("unexpected input columns")
        t, y, e, sap, q = (data[k] for k in FIELDS)
    table = {
        "TIME": t,
        "PSF_FLAT_FLUX": y,
        "PSF_FLAT_FLUX_ERR": e,
        "SAP_FLUX": sap,
        "QUARTER": q,
        "SAP_QUALITY": np.zeros(len(t), np.int32),
        "FLATTEN_MASK": np.zeros(len(t), np.int32),
    }
    rows = np.empty(len(t), dtype=[(name, arr.dtype) for name, arr in table.items()])
    for name, v in table.items():
        rows[name] = v
    data = gpu.series(rows, "observed")

    # joint17 measurement uses all positive finite PSF values, including the
    # deep eclipses that may have been clipped in the proposal pass.
    keep = np.isfinite(t + y) & (y > 0)
    t, y, q = t[keep], y[keep], q[keep]
    for i in np.unique(q):
        y[q == i] /= np.median(y[q == i])
    return data, t, (1 - y) * 1e6, q


def decision(data, t, depth, q, peak, trial):
    import screen

    # Repeat exactly one of the original refinements through the installed
    # screen rather than reimplement its single-late-event and depth flags.
    ext = screen.extended(data, [peak])
    p, h, w = trial["period"], trial["epoch"], trial["duration"]
    if (ext["period"], ext["epoch"], ext["hours"], ext["bls_snr"]) != (
        p,
        h,
        w * 24,
        trial["snr"],
    ):
        raise ValueError("refined clock changed")
    fit = diagnose(t, depth, q, p, h, ext["hours"] / 24)
    return {"flags": ext["flags"], "fit": fit}


def measure(path):
    import gpu

    data, t, depth, q = inputs(path)
    train = data[:, data[4] <= 11]
    late = data[:, data[4] > 11]
    if (
        min(train.shape[1], late.shape[1]) < 800
        or np.ptp(train[0]) < 180
        or np.ptp(late[0]) < 60
        or np.any(np.diff(q) < 0)
    ):
        return None, None
    start = time.perf_counter()
    peaks, _, count = gpu.survey(train, 60, 300)
    # gpu.refine also computes unused summaries of the default winner.
    # Only the six early BLS results can enter either selector.
    trials = gpu.refine(data, peaks, extended=True)["refits"]
    if len(trials) != 6 or not all(np.isfinite(list(v.values())).all() for v in trials):
        raise ValueError("invalid proposal set")
    best = max(range(6), key=lambda i: trials[i]["snr"])
    early = q <= 11
    t1 = time.perf_counter()
    cpu = time.process_time()
    index, scores = choose(t[early], depth[early], q[early], [v.copy() for v in trials])
    cpu = time.process_time() - cpu
    t2 = time.perf_counter()
    if index not in range(6) or len(scores) != 6:
        raise ValueError("invalid choice")
    outcomes = {str(best): decision(data, t, depth, q, peaks[best], trials[best])}
    t3 = time.perf_counter()
    if index != best:
        outcomes[str(index)] = decision(data, t, depth, q, peaks[index], trials[index])
    return {
        "peaks": peaks,
        "refits": trials,
        "trials": int(count),
        "span": [float(data[0, 0]), float(data[0, -1])],
        "scores": scores,
        "winners": [best, index],
        "outcomes": outcomes,
    }, [t1 - start, t2 - t1, cpu, t3 - t2, time.perf_counter() - t3]


def score_one(job):
    packet, token, expected = job
    if not re.fullmatch("[a-f0-9]{64}", token):
        raise ValueError("invalid task")
    if expected is None:
        return token, (None, None)
    path = packet / (token + ".npz")
    if sha(path) != expected:
        raise ValueError("changed photometry")
    return token, measure(path)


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
        jobs = ((packet, token, digest) for token, digest in sorted(tasks.items()))
        for i, (token, (prediction, cost)) in enumerate(pool.map(score_one, jobs), 1):
            out[token] = prediction
            if cost is not None:
                costs.append(cost)
            if i % 128 == 0:
                print("Scored", i, file=sys.stderr, flush=True)
    elapsed = time.perf_counter() - start
    check(station)
    if len(out) != len(tasks):
        raise ValueError("missing forecasts")
    write(packet / "forecasts.json", out)
    labels = [
        "search_wall",
        "selector_wall",
        "selector_cpu",
        "baseline_check_wall",
        "alternate_check_wall",
    ]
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
    print(
        json.dumps(
            {
                name: sha(packet / name)
                for name in ("forecasts.json", "cost.json", "receipt.json")
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("packet", type=Path)
    parser.add_argument("station", type=Path)
    args = parser.parse_args()
    run(args.packet.resolve(), args.station.resolve())
