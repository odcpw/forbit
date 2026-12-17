"""One early grid, two locked periods, at most one late check per policy."""

import argparse
import json
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
from types import FunctionType, SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "competing")]
from cards import forecast_digest
from custody import LOCK, check, read, sha, write
from generate import propose
from search import choose, decision, diagnose, inputs


def fixed_snr(train, trial):
    """Depth significance with a free baseline and a fixed box, without refitting phase."""
    p, d, h = (trial[k] for k in ("period", "duration", "epoch"))
    if not (60 <= p <= 300 and 0 < d < p and np.isfinite(h)):
        raise ValueError("unsupported clock")
    t, y, dy = train[:3]
    inside = abs((t - h + p / 2) % p - p / 2) < d / 2
    if inside.all() or not inside.any():
        return 0.0
    w = dy**-2
    a, wa = np.average(y[inside], weights=w[inside], returned=True)
    b, wb = np.average(y[~inside], weights=w[~inside], returned=True)
    return float((b - a) / np.sqrt(1 / wa + 1 / wb))


def fixed_check(data, t, depth, q, trial):
    import screen
    import transit

    p, d, h = (trial[k] for k in ("period", "duration", "epoch"))
    early = data[4] <= transit.PARAMS["last_training_quarter"]
    sums = [
        transit.estimate(transit.events(data[:, mask], p, d, h))
        for mask in (early, ~early)
    ]

    # Replace the one refit call only in this local copy of the pinned vetter.
    # Running BLS again could move the new clock to another residue.
    def fixed(data, peaks, extended):
        return {"best": trial, "training": sums[0], "holdout": sums[1]}

    namespace = dict(screen.extended.__globals__, gpu=SimpleNamespace(refine=fixed))
    ext = FunctionType(screen.extended.__code__, namespace)(data, [p])
    return {
        "flags": ext["flags"],
        "fit": diagnose(t, depth, q, p, h, ext["hours"] / 24),
    }


def select(train, t, depth, q, trials):
    if np.any(q > 11) or np.any(train[4] > 11) or len(trials) != 6:
        raise ValueError("selector inputs")
    cone, scores = choose(t, depth, q, [v.copy() for v in trials])
    candidate, info = propose(t, depth, q, [v.copy() for v in trials], cone)
    expanded = cone
    fits = list(trials)
    if candidate is not None:
        clock = {k: float(candidate[k]) for k in ("period", "epoch", "duration")}
        expanded = next(
            (
                j
                for j, f in enumerate(trials)
                if all(f[k] == v for k, v in clock.items())
            ),
            6,
        )
        if expanded == 6:
            fits.append(dict(clock, snr=fixed_snr(train, clock)))
    if not all(np.isfinite(list(v.values())).all() for v in fits):
        raise ValueError("nonfinite clock")
    return fits, [cone, expanded], scores, info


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
        or np.any(np.diff(t) <= 0)
    ):
        return None, None
    start = time.perf_counter()
    peaks, _, count = gpu.survey(train, 60, 300)
    trials = gpu.refine(data, peaks, extended=True)["refits"]
    early = q <= 11
    t1 = time.perf_counter()
    cpu = time.process_time()
    fits, picks, scores, info = select(train, t[early], depth[early], q[early], trials)
    cpu = time.process_time() - cpu
    t2 = time.perf_counter()
    out = {}
    for j in dict.fromkeys(picks):
        if j < 6:
            out[str(j)] = decision(data, t, depth, q, peaks[j], fits[j])
        else:
            out[str(j)] = fixed_check(data, t, depth, q, fits[j])
    return {
        "peaks": peaks,
        "refits": fits,
        "trials": int(count),
        "span": [float(data[0, 0]), float(data[0, -1])],
        "scores": scores,
        "winners": picks,
        "info": info,
        "outcomes": out,
    }, [t1 - start, t2 - t1, cpu, time.perf_counter() - t2]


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
        jobs = ((packet, k, h) for k, h in sorted(tasks.items()))
        for i, (token, (pred, cost)) in enumerate(pool.map(score_one, jobs), 1):
            out[token] = pred
            if cost is not None:
                costs.append(cost)
            if i % 128 == 0:
                print("Scored", i, file=sys.stderr, flush=True)
    elapsed = time.perf_counter() - start
    check(station)
    if out.keys() != tasks.keys():
        raise ValueError("missing forecasts")
    write(packet / "forecasts.json", out)
    labels = ("search_wall", "both_selectors_wall", "both_selectors_cpu", "checks_wall")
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
