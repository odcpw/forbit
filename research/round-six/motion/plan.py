"""Size PS1 cutouts from cadence and replay six-frame geometric support."""

import argparse
import json
import math
import os
import sys
import time
import warnings
from pathlib import Path
from urllib.parse import parse_qs, urlsplit
from urllib.request import Request, urlopen

import numpy as np
from astropy.io import fits
from astropy.time import Time, TimeDelta
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import distance_transform_edt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "round-five/motion"))
from collect import BASE, SIZE, read, save, sha
from support import assess

# A circular search region at the temporal midpoint is invariant to camera roll.
RADIUS = 16
PAD = 8
SCALE = 0.25
RATES = [32, 16, 8, 8]
CAP = 495 * 2**20


def plan(hours, rate):
    """Conservative six-cutout payload for a specified rate and total span."""
    if not all(math.isfinite(x) and x > 0 for x in (hours, rate)):
        raise ValueError("supply positive finite hours and arcsec/hour")
    required = hours * rate + 2 * (RADIUS + PAD)
    width = max(SIZE, 64 * math.ceil(required / SCALE / 64))
    return {
        "hours": round(float(hours), 5),
        "arcsec_per_hour": rate,
        "side_pixels": width,
        "six_file_cap_bytes": 6 * (width**2 * 4 + 65536),
        "max_hours_at_640": round((SIZE * SCALE - 2 * (RADIUS + PAD)) / rate, 5),
    }


def records(base):
    inventory = read(base / "inventory.json")
    # Check hashes, WCS, cadence and finite masks of the selected triples.
    summary = assess(base)
    blocks = []
    for b in inventory["blocks"]:
        if b["status"] != "geometry_ready":
            continue
        frames = {r["sha256"]: r for r in b["frames"] if "sha256" in r}
        rows = [frames[h] for h in b["selected"]]
        for r in rows:
            h = fits.getheader(base / (sha(r["url"].encode()) + ".fits"))
            start = Time(h["MJD-OBS"], format="mjd", scale="tai")
            middle = start + TimeDelta(h["EXPTIME"] / 2, format="sec")
            if not abs(middle.utc.mjd - r["mjd_utc"]) * 86400 < 0.001:
                raise ValueError("nominal times disagree with exposure headers")
        hours = 24 * (np.array([r["mjd_utc"] for r in rows]) - rows[0]["mjd_utc"])
        blocks.append((hours[-1], b["id"], rows, hours, b["center"]))
    blocks.sort(key=lambda b: b[:2])
    if len(blocks) < len(RATES):
        raise ValueError("pilot needs at least four qualified fields")
    return summary, blocks


def wider(rec, size):
    url = rec["url"]
    query = parse_qs(urlsplit(url).query)
    if (
        not url.startswith(BASE + "fitscut.cgi?")
        or query.get("size") != [str(SIZE)]
        or url.count(f"&size={SIZE}&") != 1
    ):
        raise ValueError("unexpected original archive URL")
    return url.replace(f"&size={SIZE}&", f"&size={size}&")


def acquire(path, url, limit):
    if path.is_file():
        return
    time.sleep(0.7)
    with urlopen(
        Request(url, headers={"User-Agent": "fOrbit motion reserve v6 geometry"}),
        timeout=100,
    ) as r:
        data = r.read(limit + 1)
        if (
            len(data) > limit
            or len(data) != int(r.headers.get("Content-Length", len(data)))
            or len(data) % 2880
            or not data.startswith(b"SIMPLE ")
        ):
            raise ValueError("incomplete or oversized warp")
    tmp = path.with_suffix(".partial")
    tmp.write_bytes(data)
    tmp.replace(path)


def masks(img, center, drift):
    """Rows are directions. Columns are candidate path midpoints."""
    y, x = np.mgrid[-RADIUS : RADIUS + 1, -RADIUS : RADIUS + 1]
    disk = x * x + y * y <= RADIUS * RADIUS
    theta = np.deg2rad(np.arange(0, 360, 15))[:, None]
    # Inverse tangent-plane projection in angular units, then actual detector WCS.
    tx = x[disk] + drift * np.cos(theta)
    ty = y[disk] + drift * np.sin(theta)
    tangent = WCS(naxis=2)
    tangent.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    tangent.wcs.crval = center
    tangent.wcs.crpix = [1, 1]
    tangent.wcs.cdelt = [1 / 3600, 1 / 3600]
    # Honor the native image frame (FK5 here) rather than treating it as ICRS.
    tangent.wcs.radesys = "ICRS"
    world = tangent.pixel_to_world(tx, ty)
    w = WCS(img.header)
    if not np.allclose(
        [s.value * 3600 for s in w.proj_plane_pixel_scales()], SCALE, atol=0.001
    ):
        raise ValueError("pixel scale")
    u, v = w.world_to_pixel(world)
    if not np.isfinite(u + v).all():
        raise ValueError("WCS inversion")
    u, v = np.rint(u).astype(int), np.rint(v).astype(int)
    finite = np.isfinite(img.data)
    valid = np.zeros(u.shape, dtype=bool)
    for i, (a, b) in enumerate(zip(u, v, strict=True)):
        # Local distance transforms avoid allocating a float map of the entire detector.
        x0, y0 = max(0, a.min() - 20), max(0, b.min() - 20)
        x1, y1 = min(finite.shape[1], a.max() + 21), min(finite.shape[0], b.max() + 21)
        inside = (a >= x0) & (b >= y0) & (a < x1) & (b < y1)
        if not inside.any():
            continue
        distances = distance_transform_edt(np.pad(finite[y0:y1, x0:x1], 1))
        valid[i, inside] = distances[1 + b[inside] - y0, 1 + a[inside] - x0] >= 18
    return valid


def compare(narrow, wide, center, width, drift):
    with fits.open(narrow) as a, fits.open(wide) as b, warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        b.verify("exception")
        if b[0].data.shape != (width, width) or any(
            a[0].header[k] != b[0].header[k]
            for k in ("FPA.TELESCOPE", "FPA.FILTER", "TIMESYS", "MJD-OBS", "EXPTIME")
        ):
            raise ValueError("unexpected exposure or shape")
        d = (width - SIZE) // 2
        if not np.array_equal(
            a[0].data, b[0].data[d : d + SIZE, d : d + SIZE], equal_nan=True
        ):
            raise ValueError("central crop mismatch")
        # Check the projections at the center and corners of the overlap.
        z = np.array([0, 0, SIZE - 1, SIZE - 1, SIZE // 2])
        t = np.array([0, SIZE - 1, 0, SIZE - 1, SIZE // 2])
        ix, iy = WCS(b[0].header).world_to_pixel(WCS(a[0].header).pixel_to_world(z, t))
        if not np.all(np.hypot(ix - d - z, iy - d - t) < 0.05):
            raise ValueError("inconsistent sky coordinates")
        return masks(a[0], center, drift), masks(b[0], center, drift)


def counts(mask):
    return {"directions": int(mask.any(axis=1).sum()), "paths": int(mask.sum())}


def pilot(base, root, fetch):
    if (
        root.is_relative_to(HERE.parents[2])
        or root.is_relative_to(base)
        or base.is_relative_to(root)
    ):
        raise ValueError("use a new private folder outside the checkout")
    summary, blocks = records(base)
    tasks = [plan(b[0], v) for b, v in zip(blocks[: len(RATES)], RATES, strict=True)]
    if sum(t["six_file_cap_bytes"] for t in tasks) > CAP:
        raise ValueError("pilot exceeds transfer budget")
    if fetch:
        root.mkdir(parents=True, exist_ok=True)
    ledger = root / "manifest.json"
    previous = read(ledger) if ledger.exists() else None
    snapshot = {
        "source_sha256": sha((base / "inventory.json").read_bytes()),
        "sizes": tasks,
        "files": [],
    }
    if not fetch and not previous:
        raise ValueError("missing frozen manifest")
    if previous and any(snapshot[k] != previous[k] for k in ("source_sha256", "sizes")):
        raise ValueError("source or plan changed")
    diagnostics = []
    for (_, _, rows, hours, center), task in zip(
        blocks[: len(RATES)], tasks, strict=True
    ):
        width = task["side_pixels"]
        narrow, wide = [], []
        for r, t in zip(rows, hours, strict=True):
            url = wider(r, width)
            path = root / (sha(url.encode()) + ".fits")
            bound = task["six_file_cap_bytes"] // 6
            if fetch and not previous:
                acquire(path, url, bound)
            if not path.is_file() or not 0 < path.stat().st_size <= bound:
                raise ValueError("missing or oversized PS1 cutout")
            receipt = {
                "file": path.name,
                "bytes": path.stat().st_size,
                "sha256": sha(path.read_bytes()),
            }
            if previous and previous["files"][len(snapshot["files"])] != receipt:
                raise ValueError("cutout changed")
            snapshot["files"].append(receipt)
            first = base / (sha(r["url"].encode()) + ".fits")
            drift = (t - hours[-1] / 2) * task["arcsec_per_hour"]
            a, b = compare(first, path, center, width, drift)
            narrow.append(a)
            wide.append(b)
        short = np.logical_and.reduce(narrow)
        long = np.logical_and.reduce(wide)
        diagnostics.append(
            {
                **task,
                "original": counts(short),
                "expanded": counts(long),
                "midpoint_sites": int(short.shape[1]),
            }
        )
    if previous and previous != snapshot:
        raise ValueError("manifest mismatch")
    if not previous:
        save(ledger, snapshot)
    return {
        "source_blocks": len(blocks),
        "nominal_blocks_by_side_then_arcsec_per_hour": {
            side: {
                v: sum(plan(b[0], v)["side_pixels"] <= side for b in blocks)
                for v in sorted(set(RATES))
            }
            for side in (SIZE, 2048, 4096)
        },
        "previous_support": summary["blocks_with_any_path_arcsec_per_hour"],
        "pilot": diagnostics,
        "bytes": sum(f["bytes"] for f in snapshot["files"]),
        "manifest_sha256": sha(ledger.read_bytes()),
        "new_independent_blocks": 0,
        "production_eligible": False,
    }


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hours", type=float)
    parser.add_argument("--rate", type=float)
    parser.add_argument("--base", type=Path)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if (
        args.hours is not None
        and args.rate is not None
        and not (args.base or args.root or args.fetch)
    ):
        result = plan(args.hours, args.rate)
    elif args.base and args.root and args.hours is None and args.rate is None:
        result = pilot(args.base.resolve(), args.root.resolve(), args.fetch)
    else:
        parser.error("supply --hours and --rate, or --base and --root [--fetch]")
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
