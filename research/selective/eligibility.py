"""Metadata-only preflight. The private output estimates opportunities before enrollment."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import sqlite3
import sys
from contextlib import closing
from datetime import UTC, datetime
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

CENSUS = "9ef99dfd5ad738772bb6bbb35b91454df40ee31467deef9456f8fb0600f14481"
MASK = "e38e50f8a8c0a075ecbdc88c7a1dbd50e88ce0131085452ccd0fd061a6defde8"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def encode(data):
    return json.dumps(
        data, sort_keys=True, allow_nan=False, separators=(",", ":")
    ).encode()


def require(ok, what):
    if not ok:
        raise ValueError(what)


def checked(path, expected):
    raw = path.read_bytes()
    require(sha(raw) == expected, "Changed metadata")
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def read_db(path):
    db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True, timeout=10)
    db.execute("pragma query_only=on")
    db.execute("pragma temp_store=memory")
    db.execute("begin")
    return closing(db)


def collect(root):
    """Read current identifiers and coordinates only. Stream privately to the operator."""
    start = datetime.now(UTC).isoformat()
    station = root / "station"
    used = set()
    tess = set()
    for path in (root / "urls").iterdir():
        if not re.fullmatch("[0-9a-f]{64}", path.name):
            continue
        url = json.loads(path.read_bytes())["url"]
        if "tesscut/" in url:
            query = parse_qs(urlsplit(url).query)
            if "ra" in query and "dec" in query:
                tess.add((float(query["ra"][0]), float(query["dec"][0])))
        k = re.search(r"/lcs/\d+/(\d+)/hlsp_kbonus", url)
        if k:
            used.add(int(k[1]))
    for file in ("panel", "kepler-cache"):
        for path in (station / file).rglob("*"):
            found = re.fullmatch(
                r"(?:kplr(\d+)-\d+_llc\.fits|(\d+)\.inputs)", path.name
            )
            if found:
                used.add(int(found[1] or found[2]))
    for source, tables in {
        "kepler": ("curves",),
        "analysis": ("blind", "considered", "measured where mission='kepler'"),
        "comparison": ("hosts", "exclusions"),
    }.items():
        with read_db(station / "reservoir" / (source + ".sqlite")) as db:
            for table in tables:
                used.update(
                    int(k) for (k,) in db.execute("select distinct k from " + table)
                )
    for p in (station / "prefetch").glob("*.fits"):
        used.add(int(p.name.split("-")[1]))
    with read_db(station / "index.db") as db:
        inv = db.execute("""select cast(kic as integer),ra,dec,
                case when mag between 11 and 15 and quarters>=15 and planets='[]' then 1 else 0 end
                from stars order by kic""").fetchall()
        for table in (
            "screens",
            "trials",
            "watchlist",
            "program_runs",
            "controls",
            "visits",
            "statistics",
            "predictions",
            "lab_crosscheck",
            "sealed_test",
            "rare_check",
            "profiles",
            "enrich",
            "news",
            "dip_epochs",
        ):
            used.update(
                int(k) for (k,) in db.execute("select distinct kic from " + table) if k
            )
        used.update(
            int(k)
            for (k,) in db.execute("""select key from jobs where lane='kepler'
             and (finished is not null or attempts>0)""")
        )
        used.update(
            int(k)
            for (k,) in db.execute("""select distinct substr(name,5) from records
                where name like 'KIC %' and source='kepler'""")
        )
        watch_centres = db.execute("""select ra,dec from
                (select kic from visits union select kic from watchlist)
                left join stars using(kic)""")
        for a, d in watch_centres:
            tess.add((float(a), float(d)))
        for (sky,) in db.execute("select sky from tile_ref"):
            tess.update(map(tuple, json.loads(sky)))
    return {
        "start": start,
        "end": datetime.now(UTC).isoformat(),
        "exposed": sorted(used),
        "tess": sorted(tess),
        "catalogue": sha(encode(inv)),
    }


def history(work):
    road = Path(__file__).resolve().parents[1] / "roadmap"

    def lock(study, field):
        return json.loads((road / study / "lock.json").read_bytes())[field]

    old = work / "reserve10/blind"
    mask = checked(old / "exclude.json", MASK)
    catalog = checked(old / "kepler.json", mask["kepler"])
    bench = work / "bench05"
    plan = checked(bench / "plan.json", lock("blind", "plan"))
    prior = checked(bench / "prior.json", plan["prior"])
    hx = checked(work / "sixhours18/exposure.json", lock("returns05", "exposure"))
    # round-eleven/timing/visits.py concatenated one *catalogue* into the
    # exposure mask. Remove just that verified block, preserving repeat uses.
    prefix = mask["positions"] + catalog
    require(prior["sky"][: len(prefix)] == prefix, "Expected catalogue block")
    tess = (
        mask["positions"]
        + prior["sky"][len(prefix) :]
        + hx["current"]
        + hx["previous"]
        + hx["reserved"]
    )
    # Coordinate guards for all prior 2-minute target identifiers.
    assigned = {int(r[3]) for r in plan["rows"]}
    ids = set(map(int, hx["ids"] + prior["tic"])) | assigned
    located = set()
    for sec in range(1, 97):
        raw = (bench / f"lists/{sec:03}.csv").read_bytes()
        require(sha(raw) == plan["lists"][str(sec)][0], "Changed pointing list")
        for line in raw.splitlines():
            if not line[:1].isdigit():
                continue
            r = line.split(b",")
            if int(r[0]) in ids:
                located.add(int(r[0]))
                tess.append([float(r[4]), float(r[5])])
    require(assigned <= located, "A prior benchmark star is missing from its lists")
    # Some prior TICs were never short-cadence targets. Resolve those
    # with the historical catalogue snapshots, keeping all reported coordinates.
    missing = ids - located
    if missing:
        for name, column, digest in (
            (
                "toi",
                "tid",
                "bb78c969ad613b0862ac4e3a9b8288acaf12fc53023ca8d0331ab452a199e382",
            ),
            (
                "nasa",
                "tic_id",
                "e03ef4b69236697b7aafad7647a307973fbe3a2970dcf84bbee674b77e689544",
            ),
        ):
            raw = (work / f"reserve5/physical/{name}.csv").read_bytes()
            require(sha(raw) == digest, "Changed historical catalogue")
            for row in csv.DictReader(raw.decode().splitlines()):
                identifier = row[column].strip().removeprefix("TIC ")
                if identifier.isdigit() and int(identifier) in missing:
                    tess.append([float(row["ra"]), float(row["dec"])])
                    located.add(int(identifier))
        require(ids <= located, "Unresolved prior target")
    return tess, prior["fields"], len(missing)


def eligible(work, now):
    import numpy as np
    from scipy.spatial import cKDTree

    def vectors(rows):
        a, d = np.deg2rad(np.asarray(rows).reshape((-1, 2))).T
        require(
            np.isfinite(a + d).all() and (abs(d) <= np.pi / 2).all(), "Invalid point"
        )
        return np.column_stack(
            (np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d))
        )

    def far(points, refs, angle, peers=False):
        tree = cKDTree(refs)
        nearest = tree.query(points, k=[2 if peers else 1])[0][:, 0]
        return nearest > 2 * math.sin(math.radians(angle / 3600) / 2) + 1e-12

    old = checked(work / "sixhours18/cold17/meta.gz", CENSUS)
    require(now["catalogue"] == sha(encode(old["stars"])), "Changed Kepler catalogue")
    used = set(old["exposed"] + old["old_test"] + old["prior"] + now["exposed"])
    previous = old["fields"] + [[a, d] for k, a, d, _ in old["stars"] if k in used]
    rows = [[k, a, d] for k, a, d, ok in old["stars"] if ok and k not in used]
    xyz = vectors([r[1:] for r in rows])
    keep = far(xyz, vectors(previous), 60)
    counts = {"quality_unused": len(rows), "kepler_separated": int(keep.sum())}
    keep[keep] = far(xyz[keep], xyz[keep], 60, True)
    counts["kepler_isolated"] = int(keep.sum())
    tess, fields, missing = history(work)
    counts["prior_tic_unlocated_in_lists"] = missing
    keep &= far(xyz, vectors(fields), 1440)
    counts["outside_fields"] = int(keep.sum())
    keep &= far(xyz, vectors(tess), 360)
    counts["outside_history"] = int(keep.sum())
    keep &= far(xyz, vectors(now["tess"]), 360)
    counts["outside_station"] = int(keep.sum())
    keep[keep] = far(xyz[keep], xyz[keep], 360, True)
    options = [
        {"kic": str(k), "ra": a, "dec": d}
        for (k, a, d), good in zip(rows, keep, strict=True)
        if good
    ]
    require(len({r["kic"] for r in options}) == len(options), "Duplicate KIC")
    return options, counts


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    sub.add_parser("collect").add_argument("root", type=Path)
    for mode in ("select", "recheck"):
        cmd = sub.add_parser(mode)
        cmd.add_argument("workspace", type=Path)
        cmd.add_argument("manifest", type=Path)
        if mode == "recheck":
            cmd.add_argument("--sha256", help="Frozen private list digest")
    args = p.parse_args()
    if args.action == "collect":
        require(not sys.stdout.isatty(), "Use only a private pipe")
        sys.stdout.buffer.write(
            gzip.compress(encode(collect(args.root)), compresslevel=1, mtime=0)
        )
        return
    live = gzip.decompress(sys.stdin.buffer.read())
    now = json.loads(live)
    rows, counts = eligible(args.workspace, now)
    stale = 0
    if args.action == "recheck":
        original = args.manifest.read_bytes()
        require(not args.sha256 or sha(original) == args.sha256, "Manifest changed")
        old = json.loads(original)
        require(
            old and len({r["kic"] for r in old}) == len(old),
            "Empty or duplicate roster",
        )
        keys = {encode(r) for r in rows}
        rows = [r for r in old if encode(r) in keys]
        stale = len(old) - len(rows)
    raw = encode(rows)
    if args.action == "select":
        os.umask(0o077)
        with args.manifest.open("xb") as dst:
            dst.write(raw)
    print(
        json.dumps(
            {
                "start": now["start"],
                "end": now["end"],
                "live_sha256": sha(live),
                "counts": counts,
                "eligible": len(rows),
                "stale": stale,
                "manifest_sha256": sha(raw),
            },
            sort_keys=True,
        )
    )
    if stale:
        raise SystemExit("Exposure changed. Do not use the old list for validation.")


if __name__ == "__main__":
    main()
