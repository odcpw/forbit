"""Blind search. Inputs contain time and flux only. No generator or key imports."""

import argparse
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path[:0] = [str(HERE), str(BASE / "round-four/adaptive")]
from acquire import load, require, sha
from outcome import commitment, digest, sources
from standalone import base, ref, votes

DT = 1765.46 / 86400
base.D = ref.CADENCE = DT
PERIODS = np.geomspace(1.0, 13.0, 16384)
WIDTHS = np.array([0.05, 0.08, 0.11, 0.15, 0.21, 0.29])


def gpu_driver(station):
    for p in ("gpu.py", "fold.cu"):
        require(
            sha((station / p).read_bytes())
            == sha((BASE.parent / "station" / p).read_bytes()),
            "different CUDA search",
        )
    sys.path.insert(0, str(station))
    import gpu

    return gpu.spectrum


def peak(t, y, scan):
    # A local BLS maximum on the same predetermined grid for both arms.
    scores, _ = scan((t, 1 + y, np.ones_like(t)), PERIODS, True)
    p = PERIODS[np.argmax(scores)]
    model = BoxLeastSquares(t, 1 + y)
    narrow = p * np.linspace(0.999, 1.001, 21)
    out = model.power(
        narrow, WIDTHS, objective="likelihood", method="fast", oversample=8
    )
    idx = np.argmax(out.power)
    return tuple(
        float(f[idx])
        for f in (out.period, out.transit_time, out.duration, out.depth_snr)
    )


def detect(t, y, scan):
    require(
        len(t) == len(y) and len(t) >= 1900 and np.isfinite(t + y).all(),
        "malformed input",
    )
    y = y - median_filter(y, size=101, mode="nearest")
    scale = ref.noise(base.curve(t, y))
    empty = {"votes": "00", "clocks": []}
    if scale <= 1e-6 or np.ptp(y) == 0:
        return empty
    p, h, w, s = peak(t, y, scan)
    mask = abs(base.phase(t, p, h)) > (w + DT) / 2 + DT
    if mask.sum() < 1000 or s < 10 * scale or np.ptp(y[mask]) == 0:
        return empty
    q, e, v, z = peak(t[mask], y[mask], scan)
    if z < 10 * scale or abs(q / p - 1) < 0.005:
        return empty
    result = votes(t, y, (p, h, w), (q, e, v))
    bits = "".join(str(int(result[k])) for k in ("separated", "guarded"))
    return {"votes": bits, "clocks": [[p, h, w], [q, e, v]] if bits != "00" else []}


def run(root, station):
    lock = load(root / "lock.json")
    cases = load(root / "cases.json")
    require(
        lock["sources"] == sources()
        and lock["cases"] == digest(cases)
        and len(cases) == 4200,
        "case set changed",
    )
    require(
        not (root / "sealed.json").exists()
        and not (root / "predictions.json").exists(),
        "already scored",
    )
    scan = gpu_driver(station)

    def one(tag):
        require(
            len(tag) == 32 and all(c in "0123456789abcdef" for c in tag),
            "invalid case token",
        )
        path = root / "inputs" / (tag + ".npz")
        require(sha(path.read_bytes()) == cases[tag], "case changed")
        with np.load(path, allow_pickle=False) as scene:
            return detect(**scene, scan=scan)

    with ThreadPoolExecutor(4) as pool:
        results = dict(zip(cases, pool.map(one, cases), strict=True))
    # Commit to pre-reveal predictions. Public tags reveal neither targets nor injection keys.
    from acquire import save

    save(root / "predictions.json", results)
    save(
        root / "sealed.json", {"lock": digest(lock), "predictions": commitment(results)}
    )
    print("Sealed", len(results), "decisions")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--station", type=Path, required=True)
    args = p.parse_args()
    os.umask(0o077)
    run(args.root, args.station.resolve())
