"""Private replay on another computer without transferring the roster or raw FITS."""

import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import study as s


def make(work, path):
    rows = s.roster(work)
    hashes = s.load(work / "later.json")
    lock = s.load(HERE / "seal.json")
    s.require(
        s.seal(work, rows, s.load(work / "predictions.json")) == lock, "early lock"
    )
    s.require(s.digest(hashes) == s.load(HERE / "result.json")["files"], "late lock")
    path.mkdir()
    for i, (((group, sector, tic, names), a, b), h) in enumerate(
        zip(rows, hashes, strict=True)
    ):
        paths = [work / "fits" / name for name in names]
        samples = {"group": group}
        for j, check in enumerate((a, b, h)):
            if not check:
                continue
            data = s.exposure(paths[j], sector + j, tic, check)
            if data is None:
                if j == 2:
                    samples["sampling"] = True
                continue
            samples[f"t{j}"], samples[f"y{j}"] = data
            if j == 2:
                with fits.open(paths[j], memmap=False) as doc:
                    tab = doc[1].data
                    t, y = tab["TIME"].astype(float), tab["PDCSAP_FLUX"].astype(float)
                    keep = (tab["QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
                    samples["x"] = t[keep]
                    samples["z"] = y[keep] / np.median(y[keep]) - 1
        np.savez_compressed(path / f"{i:04d}.npz", **samples)


def replay(path):
    with np.load(path, allow_pickle=False) as doc:
        segs = [
            (doc[f"t{i}"], doc[f"y{i}"]) if f"t{i}" in doc else None for i in range(3)
        ]
        pred = s.early(segs[:2]) if all(v is not None for v in segs[:2]) else None
        if segs[2] is not None:
            ref = s.later(segs[2], doc["x"], doc["z"])
            late = ["measured" if ref else "no_event", ref]
        else:
            late = ["sampling" if "sampling" in doc else "missing", None]
        return pred, late, s.compare(str(doc["group"]), pred, late)


def verify(folder, workers):
    s.check()
    expected = s.load(HERE / "events.json")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        preds, refs, rows = zip(
            *pool.map(replay, sorted(folder.glob("*.npz"))), strict=True
        )
    exact = (
        s.digest(preds) == s.load(HERE / "seal.json")["predictions"]
        and s.digest(refs) == s.load(HERE / "result.json")["references"]
    )
    # Astropy, BLAS and LAPACK can differ in floating-point rounding.
    for a, b in zip(rows, expected, strict=True):
        s.require(set(a) == set(b), "missing measurement")
        for name in a:
            if name in {"formal_minutes", "box", "refit"}:
                s.require(
                    np.allclose(a[name], b[name], rtol=0, atol=1e-5),
                    "different times or periods",
                )
            else:
                s.require(a[name] == b[name], "different outcome")
        for name in ("box", "refit"):
            if name in a:
                s.require(
                    np.array_equal(
                        np.asarray(a[name]) <= [0.01, 5],
                        np.asarray(b[name]) <= [0.01, 5],
                    ),
                    "decision changed",
                )
    print(
        "Private replay matched", len(rows), "rows. Both raw digests identical:", exact
    )


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--from-archive", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    opts = parser.parse_args()
    s.private(opts.folder)
    if opts.from_archive:
        s.private(opts.from_archive)
        make(opts.from_archive, opts.folder)
    else:
        verify(opts.folder, opts.workers)
