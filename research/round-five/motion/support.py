"""Aperture availability under translations. Uses only coordinates and validity masks."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from collect import geometry, read, sha, validate_cache

RATES = (1, 2, 4, 8, 16, 32)


def angles(masks, hours, rate):
    """Number of sampled position angles with at least one valid starting location."""
    x, y = np.where(masks[0].T)
    supported = 0
    for theta in np.radians(np.arange(0, 360, 15)):
        dx = np.rint(hours * rate * np.cos(theta)).astype(int)
        dy = np.rint(hours * rate * np.sin(theta)).astype(int)
        if max(abs(dx[-1]), abs(dy[-1])) >= masks[0].shape[0]:
            continue
        u, v = x, y
        for mask, i, j in zip(masks, dx, dy, strict=True):
            a, b = u + i, v + j
            inside = (a >= 0) & (b >= 0) & (a < mask.shape[1]) & (b < mask.shape[0])
            keep = mask[b[inside], a[inside]]
            u, v = u[inside][keep], v[inside][keep]
            if len(u) == 0:
                break
        supported += int(len(u) > 0)
    return supported


def assess(root):
    data = read(root / "inventory.json")
    validate_cache(root, data, read(root / "selection.json")["choices"])
    usable = {rate: 0 for rate in RATES}
    seen = set()
    frames = 0
    for block in data["blocks"]:
        frames += sum("sha256" in r for r in block["frames"])
        if block["status"] != "geometry_ready":
            continue
        selected = block["selected"]
        if len(set(selected)) != 6:
            raise ValueError("duplicate exposure")
        by_sha = {r["sha256"]: r for r in block["frames"] if "sha256" in r}
        masks = []
        times = []
        for sig in selected:
            rec = by_sha[sig]
            f = root / (sha(rec["url"].encode()) + ".fits")
            t, mask = geometry(
                f.read_bytes(), block["center"], (rec["estimated_mjd"], rec["band"])
            )
            times.append(t)
            masks.append(mask)
        dates = [int(t) for t in times]
        if (
            dates != [dates[0]] * 3 + [dates[3]] * 3
            or not 1 <= dates[3] - dates[0] <= 7
            or seen.intersection(dates)
        ):
            raise ValueError("night reuse or calendar mismatch")
        seen.update(dates)
        hours = 24 * (np.array(times) - times[0])
        if min(hours[2], hours[5] - hours[3]) < 0.5 or min(np.diff(hours)) < 8 / 60:
            raise ValueError("inadequate span")
        overlap = np.logical_and.reduce(masks).sum()
        if overlap != block["common_sites"] or overlap < 500:
            raise ValueError("geometry mismatch")
        for rate in RATES:
            usable[rate] += int(angles(masks, hours, rate) > 0)
    if len(seen) != 2 * data["geometry_ready"]:
        raise ValueError("block count mismatch")
    return {
        "instrument": data["instrument"],
        "pointings_requested": data["fields"],
        "candidate_pairs": data["candidate_pairs"],
        "attempted": len(data["blocks"]),
        "fits_files": frames,
        "geometry_ready": data["geometry_ready"],
        "independent_dates": len(seen),
        "blocks_with_any_path_arcsec_per_hour": usable,
        "ztf_blocks": 0,
        "production_eligible": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    print(json.dumps(assess(parser.parse_args().root), indent=2))
