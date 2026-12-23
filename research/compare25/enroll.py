"""Build disjoint TESS background fields using pointing lists and exposure records only."""

from pathlib import Path
import hashlib
import json
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import linear_sum_assignment
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent


def digest(data):
    return hashlib.sha256(data).hexdigest()


def xyz(points):
    a, d = np.radians(points).T
    return np.column_stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])


def arcseconds(angle):
    return 2 * np.sin(np.deg2rad(angle / 3600) / 2)


def candidates(workspace):
    inputs = {}

    def raw(name, path):
        blob = path.read_bytes()
        inputs[name] = digest(blob)
        return blob

    def doc(name, path):
        return json.loads(raw(name, path))

    prior = doc("prior", workspace / "forward19/prior.json")
    exposure = doc("exposure", workspace / "forward19/exposure.json")
    sky = (
        prior["sky"] + exposure["previous"] + exposure["reserved"] + exposure["current"]
    )
    sky += doc("live", workspace / "forward19/live.json")
    sky += doc("active", workspace / "where24-private/active.json")
    seen = set(map(int, prior["tic"] + exposure["ids"]))
    for name in (
        "forward19/products",
        "coverage24-private/seen.txt",
        "reserve23-private/seen.txt",
    ):
        seen.update(map(int, raw(name, workspace / name).split()))
    for name in ("forward", "reserve23", "coverage24"):
        roster = doc(name, HERE.parent / name / "roster.json")
        for r in roster.get("rows", roster.get("targets")):
            sky.append([r["ra"], r["dec"]])
            seen.add(int(r["tic"]))
    for field in doc("where24", HERE.parent / "where24/fields.json")["cases"]:
        sky.extend([[p["ra"], p["dec"]] for p in field["coords"]])
        sky.append(field["mid"])
    blocked = cKDTree(xyz(sky))
    fields = cKDTree(xyz(prior["fields"]))
    ids = sorted(seen)
    pool = []
    for sector in range(4, 27):
        name = f"bench05/lists/{sector:03}.csv"
        blob = raw(name, workspace / name)
        rows = np.array(
            [line.split(b",")[:6] for line in blob.splitlines() if line[:1].isdigit()],
            float,
        )
        if not np.isfinite(rows).all() or len(set(rows[:, 0])) != len(rows):
            raise ValueError("invalid target list")
        rows = rows[
            (rows[:, 3] >= 9.5) & (rows[:, 3] <= 15.5) & ~np.isin(rows[:, 0], ids)
        ]
        vec = xyz(rows[:, 4:6])
        i, j = cKDTree(vec).query_pairs(arcseconds(55), output_type="ndarray").T
        good = (
            (np.linalg.norm(vec[i] - vec[j], axis=1) >= arcseconds(10))
            & (abs(rows[i, 3] - rows[j, 3]) <= 2.5)
            & (rows[i, 1:3] == rows[j, 1:3]).all(axis=1)
        )
        for x, y in zip(i[good], j[good], strict=True):
            pair = rows[[x, y]]
            point = np.sum(vec[[x, y]], axis=0)
            a, d = point[:2], point[2]
            mid = [
                float(np.degrees(np.arctan2(a[1], a[0])) % 360),
                float(np.degrees(np.arctan2(d, np.linalg.norm(a)))),
            ]
            points = xyz([*pair[:, 4:6], mid])
            if blocked.query(points)[0].min() <= arcseconds(360) or fields.query(
                points
            )[0].min() <= arcseconds(1440):
                continue
            coords = sorted(
                [
                    dict(
                        ra=float(r[4]), dec=float(r[5]), tic=int(r[0]), tmag=float(r[3])
                    )
                    for r in pair
                ],
                key=lambda r: r["ra"],
            )
            field = digest(
                f"compare25/{sector}/{coords[0]['tic']}/{coords[1]['tic']}".encode()
            )[:12]
            pool.append(
                dict(
                    field=field,
                    sector=sector,
                    camera=int(pair[0, 1]),
                    ccd=int(pair[0, 2]),
                    coords=coords,
                    mid=mid,
                )
            )
    return sorted(pool, key=lambda r: r["field"]), inputs


def allocate(pool):
    # Treat connected overlapping patches as a single source of information.
    # Repeated appearances, close neighbours and alternate pairings stay together.
    points = xyz(
        [
            point
            for f in pool
            for point in [f["mid"]] + [[c["ra"], c["dec"]] for c in f["coords"]]
        ]
    )
    a, b = cKDTree(points).query_pairs(arcseconds(360), output_type="ndarray").T // 3
    graph = coo_matrix((np.ones(len(a)), (a, b)), shape=(len(pool), len(pool)))
    groups, which = connected_components(graph, directed=False)
    wide = np.linalg.norm(points[1::3] - points[2::3], axis=1) > arcseconds(50)
    slots = []
    calibration = (5, 8, 10, 16, 20, 23)
    for camera in range(1, 5):
        for ccd in range(1, 5):
            for start, end in [(4, 13), (14, 26)]:
                for cal, count in [(True, 2), (False, 6)]:
                    sectors = [
                        s for s in range(start, end + 1) if (s in calibration) == cal
                    ]
                    offset = 4 * (camera - 1) + ccd - 1
                    for j in range(count):
                        preferred = sectors[(offset + j) % len(sectors)]
                        slots.append((camera, ccd, start, end, cal, preferred))
    costs = np.full((len(slots), groups), np.inf)
    choices = {}
    for k, (camera, ccd, start, end, cal, preferred) in enumerate(slots):
        for r, g, extra in zip(pool, which, wide, strict=True):
            s = r["sector"]
            if (r["camera"], r["ccd"]) != (camera, ccd) or not start <= s <= end:
                continue
            if cal != (s in calibration):
                continue
            h = digest(f"draw/{k}/{r['field']}".encode())
            cost = 10000 * int(extra) + abs(preferred - s) + int(h[:10], 16) / 2**40
            if cost < costs[k, g]:
                costs[k, g] = cost
                choices[k, g] = dict(r, split="cal" if cal else "test")
    keys = linear_sum_assignment(costs)
    return sorted(
        [choices[i, j] for i, j in zip(*keys, strict=True)], key=lambda x: x["field"]
    )


def enroll(workspace):
    pool, inputs = candidates(workspace)
    rows = allocate(pool)
    if (
        len({r["field"] for r in rows}) != 256
        or len({p["tic"] for r in rows for p in r["coords"]}) != 512
    ):
        raise ValueError("duplicate field or target")
    return dict(rows=rows, inputs=inputs)


if __name__ == "__main__":
    print(
        json.dumps(enroll(Path(sys.argv[1])), sort_keys=True, indent=1, allow_nan=False)
    )
