"""Private geometry-only FFI inventory. No target request or photometry read."""

from collections import Counter
import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import os

import numpy as np
from scipy.spatial import cKDTree
from tess_stars2px import tess_stars2px_function_entry


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def unit(ra, dec):
    a, d = np.deg2rad([ra, dec])
    return np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))


def project(positions, lists, output):
    raw = positions.read_bytes()
    sky = json.loads(raw)
    if not sky or len({s["kic"] for s in sky}) != len(sky):
        raise ValueError("Empty or duplicate roster")
    ra, dec = np.array([[s["ra"], s["dec"]] for s in sky]).T
    xyz = unit(ra, dec)
    points = tess_stars2px_function_entry(np.arange(len(sky)) + 1, ra, dec)
    out = [dict(kic=s["kic"], sectors={}) for s in sky]
    checks = Counter()
    # Confirm the field orientation against contemporaneous SPOC target lists.
    # No assumption that the star itself was a SPOC target.
    hashes = {}
    for s in np.unique(points[3]):
        if not 1 <= s <= 96:
            continue
        path = lists / f"{s:03}.csv"
        hashes[int(s)] = digest(path.read_bytes())
        with path.open() as f:
            if (
                next(row for row in f if not row.startswith("#")).strip()
                != "TICID,Camera,CCD,Tmag,RA,Dec"
            ):
                raise ValueError("Unexpected SPOC list")
            table = np.loadtxt(f, delimiter=",", usecols=(1, 2, 4, 5))
        distance, row = cKDTree(unit(table[:, 2], table[:, 3])).query(xyz)
        for i in np.where(points[3] == s)[0]:
            index = int(points[0][i]) - 1
            cam, chip, x, y = [v[i].item() for v in points[4:8]]
            if not (55 <= x <= 2082 and 11 <= y <= 2038):
                checks["near_edge"] += 1
                continue
            if distance[index] > 2 * np.sin(np.deg2rad(0.75) / 2) or tuple(
                table[row[index], :2]
            ) != (cam, chip):
                checks["field_not_verified"] += 1
                continue
            checks["field_consistent"] += 1
            if distance[index] <= 2 * np.sin(np.deg2rad(3 / 3600) / 2):
                out[index]["near_spoc"] = True
            out[index]["sectors"][int(s)] = [cam, chip, float(x), float(y)]
    data = json.dumps(out, sort_keys=True, allow_nan=False).encode()
    with output.open("xb") as f:
        f.write(data)
    sets = [list(s["sectors"]) for s in out]
    return dict(
        tess_point=importlib.metadata.version("tess-point"),
        positions_sha256=digest(raw),
        manifests_sha256=digest(json.dumps(hashes, sort_keys=True).encode()),
        projection_sha256=digest(data),
        positions=len(sets),
        at_least_one=sum(bool(s) for s in sets),
        multiple=sum(len(s) > 1 for s in sets),
        across_years=sum(bool(s) and max(s) - min(s) >= 14 for s in sets),
        near_spoc=sum(bool(s.get("near_spoc")) for s in out),
        visits=dict(checks),
        sectors=dict(Counter(i for sectors in sets for i in sectors)),
    )


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("positions", "lists", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(
        json.dumps(
            project(args.positions, args.lists, args.output), sort_keys=True, indent=2
        )
    )
