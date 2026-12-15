"""Two shared CUDA folds. Baseline measurements and joint model are scored without the key."""

import argparse
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.timeseries import BoxLeastSquares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from model import accepted
from record import digest, load, require, save, sha, sources

# isort: split
import search as baseline


def detect(t, y, scan):
    # Capture only the shared proposals and spectra used by the previous detector.
    spectra = []

    def capture(data, periods, fixed):
        result = scan(data, periods, fixed)
        spectra.append((data, result))
        return result

    old = baseline.detect(t, y, capture)
    base = old["clocks"] if old["votes"][0] == "1" else []
    if len(spectra) != 2:
        return [base, []]

    # Reuse the identical Astropy maxima without a third GPU search.
    def refine(j, result):
        (x, f, _), _ = spectra[j]
        return baseline.peak(x, f - 1, lambda *_: result)[:3]

    peaks = [refine(i, spectra[i][1]) for i in (0, 1)]
    p = peaks[0][0]
    (x, clean, _), _ = spectra[1]
    sec = BoxLeastSquares(x, clean).power(
        np.array([p]), baseline.WIDTHS, method="fast", oversample=8
    )
    eclipse = (p, float(sec.transit_time[0]), float(sec.duration[0]))
    # Include a peak selected before masking. Avoid using a redundant third slot
    # for a low-order harmonic. No such exclusion on the original two proposals.
    raw = spectra[0][1]
    scores = raw[0].copy()
    for period, _, _ in peaks:
        for factor in (1 / 3, 0.5, 1.0, 2.0, 3.0):
            scores[np.abs(baseline.PERIODS / (period * factor) - 1) < 0.006] = -np.inf
    peaks.append(refine(0, (scores, raw[1])))
    residual = spectra[0][0][1] - 1
    scatter = baseline.ref.noise(baseline.base.curve(t, residual))
    return [base, accepted(t, residual, peaks, eclipse, scatter)]


def run(folder, station):
    lock = load(folder / "lock.json")
    cases = load(folder / "cases.json")
    require(
        lock["sources"] == sources()
        and digest(cases) == lock["cases"]
        and len(cases) == 4200,
        "changed inputs",
    )
    for name in ("predictions", "sealed"):
        require(not (folder / (name + ".json")).exists(), "already scored")
    scan = baseline.gpu_driver(station)

    def one(tag):
        require(
            len(tag) == 32 and all(c in "0123456789abcdef" for c in tag),
            "invalid token",
        )
        path = folder / "inputs" / (tag + ".npz")
        require(sha(path.read_bytes()) == cases[tag], "corrupt input")
        with np.load(path, allow_pickle=False) as f:
            return detect(f["t"], f["y"], scan)

    results = {}
    with ThreadPoolExecutor(5) as pool:
        for tag, result in zip(cases, pool.map(one, cases), strict=True):
            results[tag] = result
            if len(results) % 350 == 0:
                print(len(results), "processed", flush=True)
    require(sources() == lock["sources"], "changed code")
    save(folder / "predictions.json", results)
    save(
        folder / "sealed.json",
        {
            "lock": digest(lock),
            "predictions": digest(
                {k: [digest(c) for c in v] for k, v in results.items()}
            ),
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("station", type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    run(args.folder, args.station.resolve())
