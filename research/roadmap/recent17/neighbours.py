"""Use local stars in the same ZTF frames to test for shared photometric changes."""

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import shifts
from sparse import audit, coordinates, normalized, positions, read, require, seal, sha


def detections(work, rows):
    cone = work / "field/cone.csv"
    require(sha(cone) == read(cone.with_name("cone.csv.meta"))["sha256"], "cone")
    lookup = {r["expid"]: i for i, r in enumerate(rows)}
    require(len(lookup) == len(rows), "exposure duplication")
    matches = []
    with cone.open() as f:
        for count, r in enumerate(csv.DictReader(f), 1):
            i = lookup.get(r["expid"])
            if i is None or int(r["catflags"]):
                continue
            if all(
                r[k] == rows[i][k]
                for k in ("filtercode", "field", "ccdid", "qid", "mjd")
            ):
                matches.append((i, r))
    return count, matches


def associate(work, rows):
    count, d = detections(work, rows)
    stars = audit.table(work / "data/f.csv")
    center = coordinates(positions(work)[0][0][0], 2016)
    eligible = [
        10 < audit.sep(g, center) <= 55 and bool(g["pmra"] and g["pmdec"])
        for g in stars
    ]
    year = audit.Time([float(r["mjd"]) for r in rows], format="mjd", scale="utc").jyear
    obs = audit.SkyCoord(
        [float(r["ra"]) for _, r in d], [float(r["dec"]) for _, r in d], unit="deg"
    )
    which = np.array([i for i, _ in d])
    xyz = obs.cartesian.xyz.value.T
    found = np.zeros(len(d), dtype=int)
    matched = []
    for j, g in enumerate(stars):
        if g["pmra"] and g["pmdec"]:
            model = coordinates(g, year).cartesian.xyz.value.T[which]
        else:
            model = audit.SkyCoord(
                float(g["ra"]), float(g["dec"]), unit="deg"
            ).cartesian.xyz.value
        distance = np.sum((xyz - model) ** 2, axis=1)
        inside = distance < (2 * np.sin(np.radians(1 / 3600) / 2)) ** 2
        found += inside
        if eligible[j]:
            matched.extend((distance[k], j, k) for k in np.flatnonzero(inside))
    picked = {}
    bindings = defaultdict(set)
    for _, j, k in sorted(matched):
        if found[k] != 1:
            continue
        i, r = d[k]
        bindings[r["oid"]].add(j)
        picked.setdefault((i, j), r)
    own = {r["oid"] for r in rows}
    keep = {oid for oid, s in bindings.items() if len(s) == 1 and oid not in own}
    cells = {(i, j): r for (i, j), r in picked.items() if r["oid"] in keep}
    return {
        "rows": count,
        "same_frame_rows": len(d),
        "catalogue_stars": sum(eligible),
        "matches": len(cells),
    }, cells


def cohort(work):
    _, _, rows, group, base, trials = shifts.inputs(work)
    info, cells = associate(work, rows)
    refs = defaultdict(list)
    for (i, _), r in cells.items():
        if base[i]:
            refs[r["oid"]].append(float(r["mag"]))
    scale = {
        k: np.median(m)
        for k, m in refs.items()
        if len(m) >= 10 and np.isfinite(m).all()
    }
    target = defaultdict(list)
    for i, r in enumerate(rows):
        if base[i]:
            target[group[i]].append(float(r["mag"]))
    # Scale per identifier. Magnitude differences only define the alternate cohort.
    center = {k: np.median(m) for k, m in target.items()}
    membership = []
    for (i, j), r in sorted(cells.items()):
        oid = r["oid"]
        if oid in scale:
            membership.append(
                (i, j, oid, bool(abs(scale[oid] - center[group[i]]) <= 1.5))
            )
    return rows, group, base, trials, info, cells, membership, refs


def design(work):
    rows, _, _, _, info, _, members, _ = cohort(work)
    vsx = (work / "field/vsx.tsv").read_text()
    require(
        "#Table\tB_vsx_vsx:" in vsx
        and "#Column\tPeriod" in vsx
        and not any(
            line.strip() and not line.startswith("#") for line in vsx.splitlines()
        ),
        "review VSX rows",
    )
    return {
        "methods": {
            k: sha(HERE / k)
            for k in (
                "neighbours.py",
                "Field.md",
                "shifts-lock.json",
                "shifts.py",
                "sparse-lock.json",
                "sparse-results.json",
            )
        },
        "cone": sha(work / "field/cone.csv"),
        "vsx": sha(work / "field/vsx.tsv"),
        "target": len(rows),
        **info,
        "selection": seal(members),
        "stars": len({m[1] for m in members}),
        "pairs": len(members),
        "similar_stars": len({m[1] for m in members if m[3]}),
    }


def adjust(values):
    ok = np.isfinite(values).sum(axis=1) >= 3
    common = np.full(len(values), np.nan)
    common[ok] = np.nanmedian(values[ok], axis=1)
    return ok, common


def tally(matrix, rows, loss, trials):
    valid, common = adjust(matrix)
    corrected = 1 - (1 - loss) / common
    report = {}
    for name, windows in trials.items():
        mask, n = windows[0]
        m = mask & valid

        def depth(x, m=m, n=n):
            return shifts.median_ppm(shifts.by_cycle(x, m, n))

        report[name] = {
            "planned": int(mask.sum()),
            "supported": int(m.sum()),
            "cycles": shifts.sizes(m, n)[0],
            "original_ppm": depth(loss),
            "corrected_ppm": depth(corrected),
            "field_ppm": depth(1 - common),
        }
    mask, n = trials["primary_refit"][0]
    m = mask & valid
    primary = report["primary_refit"]
    primary["comparison_counts"] = np.isfinite(matrix[mask]).sum(axis=1).tolist()
    primary["cycles_corrected_ppm"] = [
        round(float(x) * 1e6) for x in shifts.by_cycle(corrected, m, n)
    ]
    primary["bands"] = {}
    filters = np.array([r["filtercode"] for r in rows])
    for band in sorted(set(filters)):
        use = m & (filters == band)
        primary["bands"][str(band)] = [
            int(sum(use)),
            shifts.median_ppm(shifts.by_cycle(corrected, use, n)),
        ]
    if m.any():
        threshold = np.median(shifts.by_cycle(corrected, m, n))
        controls = [
            np.median(shifts.by_cycle(corrected, w & valid, c))
            for w, c in trials["primary_refit"][1:]
            if all(
                a >= b
                for a, b in zip(
                    shifts.sizes(w & valid, c), shifts.sizes(m, n), strict=True
                )
            )
        ]
        primary["shifted"] = [int(sum(x >= threshold for x in controls)), len(controls)]
    omit = []
    for j in range(matrix.shape[1]):
        ok, adjusted = adjust(np.delete(matrix, j, axis=1))
        omit.append(
            shifts.median_ppm(shifts.by_cycle(1 - (1 - loss) / adjusted, mask & ok, n))
        )
    primary["drop_star_ppm"] = omit
    return report


def measure(work):
    require(design(work) == read(HERE / "neighbours-lock.json"), "reference commitment")
    rows, group, base, trials, _, cells, members, refs = cohort(work)
    ok, loss = normalized("ztf", rows, group, base)
    require(ok.all(), "target mask")
    scale = {k: np.median(10 ** (-0.4 * np.array(m))) for k, m in refs.items()}
    results = {}
    for kind in ("all", "similar"):
        use = [m for m in members if kind == "all" or m[3]]
        stars = sorted({m[1] for m in use})
        matrix = np.full((len(rows), len(stars)), np.nan)
        for i, j, oid, _ in use:
            f = 10 ** (-0.4 * float(cells[i, j]["mag"])) / scale[oid]
            require(np.isfinite(f) and f > 0, "comparison flux")
            matrix[i, stars.index(j)] = f
        results[kind] = tally(matrix, rows, loss, trials)
    return results


if __name__ == "__main__":
    mode, folder = sys.argv[1:]
    print(
        json.dumps(
            {"freeze": design, "measure": measure}[mode](Path(folder)),
            sort_keys=True,
            indent=2,
            allow_nan=False,
        )
    )
