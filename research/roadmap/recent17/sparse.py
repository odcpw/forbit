"""One-system check. Count occupied cycles before measuring in-window flux."""

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from spatial import NAMES, audit, positions, read, require, seal, sha

SIDES = ("faint", "bright")
CLOCKS = ("refit", "original", "any", "all")


def coordinates(g, year):
    base = audit.SkyCoord(float(g["ra"]), float(g["dec"]), unit="deg")
    return base.spherical_offsets_by(
        *(float(g[k]) * (year - 2016) * audit.u.mas for k in ("pmra", "pmdec"))
    )


def streams(folder, side, g):
    def path(k):
        return folder / (side + "." + k)

    (dr4,) = [
        r
        for r in audit.table(path("gaia.csv"))
        if audit.sep(r, coordinates(g, float(r["ref_epoch"]))) < 1
    ]
    epochs = audit.table(path("epoch"))
    require(
        all(r["source_id"] == dr4["source_id"] for r in epochs), "wrong Gaia source"
    )
    rows = [
        r
        for r in epochs
        if int(r["g_n_obs"]) > 0 and np.isfinite(float(r["g_obs_time"] or "nan"))
    ]
    times = audit.Time(
        [float(r["g_obs_time"]) + 2455197.5 for r in rows], format="jd", scale="tcb"
    ).tdb.jd
    yield (
        "gaia",
        len(epochs),
        times,
        rows,
        [r["transit_id"] for r in rows],
        ["G"] * len(rows),
    )

    cone = read(path("cone.json"))
    require(not cone["truncated"], "cone truncated")
    stars = [r for r in cone["rows"] if audit.sep(r, coordinates(g, 2016)) < 1]
    if not stars:
        require(not path("asas.csv").exists(), "unmatched curve")
        yield "asas", None, [], [], [], []
    else:
        (star,) = stars
        lines = path("asas.csv").read_text().splitlines()
        obj = next(
            json.loads(line[10:]) for line in lines if line.startswith("# object: ")
        )
        require(
            obj["star_id"] == star["star_id"] and "# time: bjd TDB, jd UTC" in lines,
            "ASAS-SN",
        )
        records = list(csv.DictReader(x for x in lines if not x.startswith("#")))
        rows = [r for r in records if int(r["quality"]) == 0 and int(r["detected"])]
        yield (
            "asas",
            len(records),
            [float(r["bjd"]) for r in rows],
            rows,
            [(r["camera"], r["image_num"]) for r in rows],
            [(r["field"], r["camera"], r["band"]) for r in rows],
        )

    records = audit.table(path("ztf.csv"))
    rows = [r for r in records if int(r["catflags"]) == 0]
    if not rows:
        yield "ztf", len(records), [], [], [], []
        return
    when = audit.Time(
        [float(r["mjd"]) for r in rows],
        format="mjd",
        scale="utc",
        location=audit.EarthLocation.from_geodetic(-116.86, 33.36, 1700),
    )
    pos = coordinates(g, when.jyear)
    observed = audit.SkyCoord(
        [float(r["ra"]) for r in rows], [float(r["dec"]) for r in rows], unit="deg"
    )
    distances = observed.separation(pos).arcsec
    selected = {}
    for i in np.argsort(distances, kind="stable"):
        if distances[i] < 1:
            selected.setdefault(rows[i]["expid"], i)
    indices = sorted(selected.values())
    cut = [rows[i] for i in indices]
    bjd = (
        (when[indices].tdb + when[indices].light_travel_time(pos[indices])).jd
        if indices
        else []
    )
    yield (
        "ztf",
        len(records),
        bjd,
        cut,
        [r["expid"] for r in cut],
        [r["oid"] for r in cut],
    )


def windows(spec, t):
    h, p = spec["predictions"][0]
    c = spec["variance"]
    use = np.ones(t.size, dtype=bool)
    events = {}
    for name, width in zip(NAMES, spec["widths"], strict=True):
        phase = spec["phase"] if name == "secondary" else 0.0
        n = np.rint((t - h) / p - phase).astype(int)
        j = n + phase
        center = h + p * j
        sigma = np.sqrt(c["epoch_var"] + 2 * j * c["cross"] + j**2 * c["period_var"])
        grid = [
            e + (np.rint((center - e) / q - phase) + phase) * q
            for e, q in spec["predictions"]
        ]
        grid.extend([center - 2 * sigma, center + 2 * sigma])
        offsets = np.abs(np.array(grid) - t)
        use &= (offsets > 1.6 * width).all(axis=0)
        core = offsets <= width / 2
        events[name] = (
            n,
            dict(
                zip(
                    CLOCKS,
                    [core[0], core[1], core.any(axis=0), core.all(axis=0)],
                    strict=True,
                )
            ),
        )
    return use, events


def census(work):
    spec = read(work / "ephemeris.json")
    require(
        sha(work / "ephemeris.json") == read(HERE / "windows-lock.json")["forecast"],
        "forecast",
    )
    stars, _ = positions(work)
    for side, (g, _) in zip(SIDES, stars, strict=True):
        for survey, total, times, rows, ids, groups in streams(
            work / "sparse", side, g
        ):
            require(
                len(rows) == len(times) == len(groups) == len(ids) == len(set(ids)),
                "exposure identity",
            )
            t = np.array(times) - audit.BKJD
            require(np.isfinite(t).all(), "invalid time")
            base, events = windows(spec, t)
            yield side, survey, total, t, rows, ids, groups, base, events


def counts(n, masks):
    return {
        k: [
            int(v.sum()),
            len(np.unique(n[v])),
            int(sum(np.unique(n[v], return_counts=True)[1] > 1)),
        ]
        for k, v in masks.items()
    }


def freeze(work):
    files = sorted(
        p for p in (work / "sparse").iterdir() if not p.name.endswith(".meta")
    )
    for path in files:
        require(
            sha(path) == read(path.with_name(path.name + ".meta"))["sha256"], "receipt"
        )
    result = {
        "inputs": {
            p.name: sha(p) for p in files + [work / "data/f.csv", work / "data/t.tsv"]
        },
        "methods": {
            n: sha(HERE / n)
            for n in (
                "sparse.py",
                "External.md",
                "spatial-lock.json",
                "spatial.py",
                "windows-lock.json",
                "apertures.json",
                "../independent17/audit.py",
                "../../../station/science.py",
            )
        },
        "coverage": {s: {} for s in SIDES},
    }
    pooled = {
        side: {phase: {k: set() for k in CLOCKS} for phase in NAMES} for side in SIDES
    }
    for side, survey, total, t, _, ids, groups, base, events in census(work):
        for phase, (n, masks) in events.items():
            for key, mask in masks.items():
                pooled[side][phase][key].update(n[mask])
        result["coverage"][side][survey] = {
            "records": total,
            "exposures": len(t),
            "reference": int(base.sum()),
            "prediction": seal(
                [
                    np.round(t, 8).tolist(),
                    ids,
                    groups,
                    base.tolist(),
                    {
                        k: [n.tolist(), [v.tolist() for v in masks.values()]]
                        for k, (n, masks) in events.items()
                    },
                ]
            ),
            **{name: counts(*event) for name, event in events.items()},
        }
    result["distinct_cycles"] = {
        side: {
            phase: {k: len(events) for k, events in masks.items()}
            for phase, masks in by_phase.items()
        }
        for side, by_phase in pooled.items()
    }
    return result


def normalized(survey, rows, groups, base):
    def flux(row):
        if survey == "ztf":
            return 10 ** (-0.4 * float(row["mag"] or "nan"))
        return float(row["g_flux" if survey == "gaia" else "flux"] or "nan")

    f = np.array([flux(r) for r in rows])
    ok = np.isfinite(f) & (f > 0)
    for key in set(groups):
        use = np.array([g == key for g in groups]) & ok
        if (use & base).any():
            f[use] /= np.median(f[use & base])
        else:
            ok[use] = False
    return ok, 1 - f


def measure(work):
    require(freeze(work) == read(HERE / "sparse-lock.json"), "input lock")
    scales = read(HERE / "apertures.json")["phases"]
    depths = {
        p: scales[k][1]["psf_ppm"]
        for p, k in zip(NAMES, ("main", "fitted"), strict=True)
    }
    result = {s: {"surveys": {}} for s in SIDES}
    for side in SIDES:
        occupied = {p: {k: set() for k in CLOCKS} for p in NAMES}
        estimates = []
        for pos, survey, _, t, rows, _, groups, base, events in census(work):
            if side != pos or not len(rows):
                continue
            ok, loss = normalized(survey, rows, groups, base)
            scatter = audit.science.mad(loss[base & ok]) * 1e6
            require(scatter > 0 and np.isfinite(scatter), "unmeasurable reference")
            doc = {"excluded": int(sum(~ok)), "scatter_ppm": round(float(scatter))}
            result[side]["surveys"][survey] = doc
            for event, (n, masks) in events.items():
                fixed = {}
                for key, mask in masks.items():
                    valid = mask & ok
                    cycles = np.unique(n[valid])
                    occupied[event][key].update(int(x) for x in cycles)
                    if key in ("refit", "original"):
                        fixed[key] = [
                            round(float(np.median(loss[valid & (n == j)]) * 1e6))
                            for j in cycles
                        ]
                points = int(sum(masks["refit"] & ok))
                doc[event] = {
                    "points": points,
                    "cycles": len(fixed["refit"]),
                    "ideal_snr": [
                        round(float(depths[event] * np.sqrt(size) / scatter), 3)
                        for size in (points, len(fixed["refit"]))
                    ],
                }
                estimates.append((event, doc[event], fixed))
        result[side]["distinct_cycles"] = {
            p: {k: len(v) for k, v in data.items()} for p, data in occupied.items()
        }
        for event, record, fixed in estimates:
            if len(occupied[event]["refit"]) >= 2:
                record["cycle_ppm"] = fixed
    return result


if __name__ == "__main__":
    if sys.argv[1] == "freeze":
        result = freeze(Path(sys.argv[2]))
    elif sys.argv[1] == "measure":
        result = measure(Path(sys.argv[2]))
    elif sys.argv[1] == "seal":
        result = {
            "prediction": sha(HERE / "sparse-lock.json"),
            "measurements": sha(Path(sys.argv[2])),
        }
    else:
        raise ValueError("stage")
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
