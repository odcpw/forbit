"""Invert every timestamp independently into a (cycle, phase, flank, offset) key.
Read only TIME and QUALITY. Validate every stored selection including exclusions.
"""

import sys
import pathlib
import json
import hashlib
import numpy as np
from astropy.io import fits


def invert(table, row, *, decimal_boundary=False):
    times = table["TIME"].astype(np.float64)
    indices = np.flatnonzero(np.isfinite(times) & (table["QUALITY"] == 0))
    t = times[indices]
    if t.size < 6000 or np.ptp(t) < 15:
        return b"", 0, 0
    k = row["slots"]
    p = row["period"]
    e = row["epoch"]
    duration = row["hours"] / 24
    # Use the registered floating-point order at exact quarter-duration boundaries.
    h = int(row["hours"] * 7.5) if decimal_boundary else int((duration / 4) / (1 / 720))
    # Assign each observed time to its closest phase and closest flank.
    j = np.rint((t - e) * k / p).astype(int)
    phase = j % k
    cycle = j // k
    step = (t - e - j * (p / k)) / duration
    flank = np.rint(step).astype(int)
    delta = (step - flank) * duration * 720
    offset = np.rint(delta).astype(int)
    dist = np.abs(delta - offset)
    good = (np.abs(flank) <= 1) & (np.abs(offset) <= h) & (dist < 0.5)
    if not good.any():
        return b"", 0, 0
    n0 = cycle[good].min()
    n1 = cycle[good].max()
    grid = np.full((n1 - n0 + 1, k, 3, 2 * h + 1), -1, dtype="<i4")
    # Prefer the nearest one per slot; on a tie the earlier timestamp wins.
    ix = np.flatnonzero(good)
    ordered = ix[np.argsort(dist[ix], kind="stable")]
    keys = np.ravel_multi_index(
        (cycle[ordered] - n0, phase[ordered], flank[ordered] + 1, offset[ordered] + h),
        grid.shape,
    )
    _, first = np.unique(keys, return_index=True)
    idx = ordered[first]
    grid[cycle[idx] - n0, phase[idx], flank[idx] + 1, offset[idx] + h] = indices[idx]
    common = np.min(grid, axis=(1, 2)) >= 0
    kept = (common.sum(axis=1) >= 5) & (10 * common.sum(axis=1) >= 7 * (2 * h + 1))
    bits = bytearray()
    for i in np.flatnonzero(kept):
        bits += np.array([i + n0, common[i].sum()], "<i4").tobytes()
        bits += grid[i][..., common[i]].tobytes()
    return bytes(bits), int(kept.sum()), int(common[kept].sum())


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    directory = pathlib.Path(sys.argv[1])
    rows = json.loads(pathlib.Path(sys.argv[2]).read_bytes())["rows"]
    cov = json.loads((directory / "coverage.json").read_bytes())["rows"]
    counts = np.zeros(3, dtype=int)
    for row, host in zip(rows, cov, strict=True):
        assert row["tic"] == host["tic"]
        for name, visit in zip(row["products"], host["visits"], strict=True):
            if "support" not in visit:
                print("unusable input", name, visit["status"])
                continue
            with fits.open(directory / "fits" / name, memmap=True) as f:
                b, n, a = invert(f[1].data, row)
                if row["hours"] == 2.4:
                    _, alternate, _ = invert(f[1].data, row, decimal_boundary=True)
                    print(
                        "Rounding check",
                        row["tic"],
                        visit["sector"],
                        "cycles",
                        n,
                        "vs",
                        alternate,
                    )
            assert (
                n == visit["cycles"]
                and a == visit["offsets"]
                and hashlib.sha256(b).hexdigest() == visit["support"]
            ), (name, n, a, visit)
            counts += [1, n, a]
    print("Reverse assignment matched (files, cycles, common offsets)", counts.tolist())
