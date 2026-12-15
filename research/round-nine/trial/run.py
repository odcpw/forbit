"""Two stages. The CUDA search never opens a future light curve. Neither receives the key."""

import argparse
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common9 import (
    EIGHT,
    digest,
    load,
    methods,
    require,
    save,
    seal,
    sha,
    validate_inputs,
)

sys.path[:0] = [
    str(HERE.parent / "rotation"),
    str(HERE.parent / "forecast"),
    str(EIGHT / "joint"),
]
import activity
import detector
from predict import predict

candidate = detector.baseline
candidate.DT = candidate.base.D = candidate.ref.CADENCE = activity.D


def measure(t, y, scan):
    # The 1900-point K2 acquisition floor in round seven would discard
    # valid TESS sectors. Share both spectra and Astropy refinements.
    require(
        len(t) == len(y) and len(t) >= 1200 and np.isfinite(t + y).all(),
        "invalid input",
    )
    z = y - candidate.median_filter(y, size=101, mode="nearest")
    noise = candidate.ref.noise(candidate.base.curve(t, z))
    if noise <= 1.0e-6 or np.ptp(z) == 0:
        return [[], [], False]
    raw, _ = scan((t, 1 + z, np.ones_like(t)), candidate.PERIODS, True)

    def refine(scores):
        return candidate.peak(t, z, lambda *_: (scores, None))

    p, h, w, strength = refine(raw)
    mask = abs(candidate.base.phase(t, p, h)) > (w + activity.D) / 2 + activity.D
    if mask.sum() < 1000 or strength < 10 * noise or np.ptp(z[mask]) == 0:
        return [[], [], False]
    q, e, v, s = candidate.peak(t[mask], z[mask], scan)
    peaks = [(p, h, w), (q, e, v)]
    old = []
    if (
        s >= 10 * noise
        and abs(q / p - 1) >= 0.005
        and candidate.votes(t, z, *peaks)["separated"]
    ):
        old = [list(row) for row in peaks]
    sec = candidate.BoxLeastSquares(t[mask], 1 + z[mask]).power(
        np.array([p]), candidate.WIDTHS, method="fast", oversample=8
    )
    eclipse = (p, float(sec.transit_time[0]), float(sec.duration[0]))
    alternate = raw.copy()
    for period in (p, q):
        for factor in (1 / 3, 0.5, 1.0, 2.0, 3.0):
            alternate[
                np.abs(candidate.PERIODS / (period * factor) - 1) < 0.006
            ] = -np.inf
    peaks.append(refine(alternate)[:3])
    series = (1 + z) - 1
    scatter = candidate.ref.noise(candidate.base.curve(t, series))
    pair = detector.accepted(t, series, peaks, eclipse, scatter)
    return [old, pair, activity.support(t, y, pair) if pair else False]


def run(folder, stage, station):
    lock, cases = validate_inputs(folder)
    first = stage == "search"
    dest = folder / ("predictions.json" if first else "forecast.json")
    stamp = folder / ("sealed.json" if first else "forecast-seal.json")
    require(not stamp.exists() and not dest.exists(), "stage already complete")
    if first:
        require(
            station is not None and not (folder / "future").exists(),
            "early-only directory required",
        )
        scan = candidate.gpu_driver(station.resolve())
    else:
        pred = load(folder / "predictions.json")
        early = seal(lock, pred)
        require(
            set(pred) == set(cases)
            and early == load(folder / "sealed.json") == load(HERE / "sealed.json"),
            "uncommitted training decisions",
        )

    def read(tag, i):
        path = folder / ("future" if i else "early") / (tag + ".npz")
        require(sha(path.read_bytes()) == cases[tag][i], "corrupt inputs")
        with np.load(path, allow_pickle=False) as doc:
            return doc["t"], doc["y"]

    def score(tag):
        if first:
            return measure(*read(tag, 0), scan)
        pair = pred[tag][1]
        if not pair:
            require(
                sha((folder / "future" / (tag + ".npz")).read_bytes()) == cases[tag][1],
                "corrupt future",
            )
            return False
        return predict(*read(tag, 0), *read(tag, 1), pair)

    decisions = {}
    with ThreadPoolExecutor(5) as pool:
        for tag, outcome in zip(cases, pool.map(score, cases), strict=True):
            decisions[tag] = outcome
            if len(decisions) % 350 == 0:
                print("Processed", len(decisions), flush=True)
    require(methods() == lock["methods"], "source drift")
    save(dest, decisions)
    result = (
        seal(lock, decisions)
        if first
        else {"early": digest(early), "forecast": digest(decisions)}
    )
    save(stamp, result)
    print("Sealed", stage, digest(result), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=["search", "forecast"])
    p.add_argument("folder", type=Path)
    p.add_argument("--station", type=Path)
    args = p.parse_args()
    os.umask(0o077)
    run(args.folder, args.stage, args.station)
