"""Score one anonymized track at a time on a station with a shared GPU lock."""

import argparse
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from integrity import HERE, check, sha
from model import diagnose

sys.path.insert(0, str(HERE.parent / "harmonic"))
import diagnostic


def assess(t, depth, q, clock):
    estimate = diagnose(t, depth, q, *clock)
    old = diagnostic.diagnose(t, depth, q, *clock)
    flag = diagnostic.decision(old)
    return {
        "joint": estimate,
        "prior": None
        if old is None
        else {
            "n": int(old[0]),
            "short": flag in ("repeat", "extra", "unresolved"),
            "extra": flag == "extra",
            "decision": flag,
        },
    }


def full(t, y, e, sap, q):
    # Deliberately no access to the planted clock in this function.
    import gpu
    import screen

    d = {
        "TIME": t,
        "PSF_FLAT_FLUX": y,
        "PSF_FLAT_FLUX_ERR": e,
        "SAP_FLUX": sap,
        "QUARTER": q,
        "SAP_QUALITY": np.zeros(len(t), np.int32),
        "FLATTEN_MASK": np.zeros(len(t), np.int32),
    }
    a = np.empty(len(t), dtype=[(name, arr.dtype) for name, arr in d.items()])
    for name, v in d.items():
        a[name] = v
    x = gpu.series(a, "observed")
    early = x[4] <= 11
    train = x[:, early]
    if (
        min(early.sum(), (~early).sum()) < 800
        or np.ptp(train[0]) < 180
        or np.ptp(x[0, ~early]) < 60
    ):
        return None
    peaks, _, trials = gpu.survey(train, 60, 300)
    ext = screen.extended(x, peaks)
    clock = (ext["period"], ext["epoch"], ext["hours"] / 24)
    return {
        "peaks": peaks,
        "trials": int(trials),
        "clock": clock,
        "flags": ext["flags"],
        "span": [float(x[0, 0]), float(x[0, -1])],
    }


def measure(p):
    with np.load(p, allow_pickle=False) as data:
        t, y, e, sap, q = (data[name] for name in ("t", "y", "e", "sap", "q"))
        found = full(t, y, e, sap, q)
        keep = np.isfinite(t + y) & (y > 0)
        t, y, q = t[keep], y[keep], q[keep]
        for j in np.unique(q):
            y[q == j] /= np.median(y[q == j])
        if np.any(np.diff(q) < 0):
            return None
        depth = (1 - y) * 1e6
        if found:
            found["forecasts"] = assess(t, depth, q, found["clock"])
        return {"known": assess(t, depth, q, data["clock"]), "found": found}


def score_one(job):
    packet, token, expected = job
    if not re.fullmatch("[0-9a-f]{64}", token):
        raise ValueError("invalid token")
    p = packet / (token + ".npz")
    if expected is not None and sha(p) != expected:
        raise ValueError("invalid input")
    return token, measure(p) if expected is not None else None


def run(packet, station):
    check(station)
    sys.path.insert(0, str(station / "station"))
    receipt = json.loads((packet / "receipt.json").read_bytes())
    tasks = json.loads((packet / "tasks.json").read_bytes())
    if (
        receipt["lock"] != sha(HERE / "lock.json")
        or receipt["tasks"] != sha(packet / "tasks.json")
        or len(tasks) != 384 * 7
    ):
        raise ValueError("wrong test")
    target = packet / "predictions.json"
    output = {}
    with ProcessPoolExecutor(2, mp_context=get_context("spawn")) as pool:
        jobs = ((packet, token, digest) for token, digest in sorted(tasks.items()))
        for i, (token, row) in enumerate(pool.map(score_one, jobs), 1):
            output[token] = row
            if i % 128 == 0:
                print("Scored", i, file=sys.stderr, flush=True)
    check(station)
    with target.open("x") as f:
        print(
            json.dumps(output, allow_nan=False, sort_keys=True, separators=(",", ":")),
            file=f,
        )
    print(
        json.dumps(
            {"receipt": sha(packet / "receipt.json"), "predictions": sha(target)},
            sort_keys=True,
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("packet", type=Path)
    parser.add_argument("station", type=Path)
    args = parser.parse_args()
    run(args.packet, args.station.resolve())
