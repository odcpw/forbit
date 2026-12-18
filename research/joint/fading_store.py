"""Opt-in development store for previously examined Fading pairs.

probe ROOT runs in memory. ingest ROOT writes only station/joint/fading.sqlite.
verify ROOT rechecks stored checksums. store.records(path) exposes independent bands
in fractional flux and BJD(TDB) - 2454833 days. No inferred clocks, network calls,
period proposals, ranking, or updates to the live survey. The original inputs still
hold quality flags, upper limits and absolute photometry.
"""
import argparse
from collections import Counter, defaultdict
from contextlib import closing
import csv
import json
import math
import os
from pathlib import Path
import sqlite3
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import store
from overlap import report, snapshot

BASE = "https://asassn-v3.ifa.hawaii.edu/v3/stars/"
BJD0 = 2454833
LOG_SCALE = math.log(10) / 2.5


def require(valid, message):
    if not valid:
        raise ValueError(message)


def paired_inputs(root, doc, source):
    """Require the unique Sky Patrol cone hit and agreement of both archive IDs."""
    row = doc["evidence"]["row"]
    require(doc["program"] == "Fading" and doc["target"] == row["source_id"] == source,
            "Different Gaia target")
    inputs = [item for item in doc["inputs"] if item["url"].startswith(BASE)]
    require(len(inputs) == 3 and inputs[0]["url"].startswith(BASE + "cone?"),
            "Unexpected Sky Patrol references")
    cone, gaia, lc = (store.read_input(root, r) for r in inputs)
    area, g = json.loads(cone), json.loads(gaia)
    require(area["truncated"] is False and len(area["rows"]) == 1 and area["r"] == 10
            and all(abs(float(area[x]) - float(row[x])) <= 1e-6 for x in ("ra", "dec")),
            "Ambiguous cone")
    star = area["rows"][0]
    sid = star["star_id"]
    base = BASE + str(sid)
    require(0 <= star["sep_arcsec"] <= 2 and g["star_id"] == sid
            and g["gaia_release"] == "dr4" and g["source_id"] == source
            and inputs[1]["url"] == base + "/gaia/photometry"
            and inputs[2]["url"] == base + "/lc?format=csv&exclude_quality=1559&rows=all",
            "Archive counterpart mismatch")
    lines = lc.decode("utf-8-sig").splitlines()
    obj, = [json.loads(x[10:]) for x in lines if x.startswith("# object: ")]
    require(obj["star_id"] == sid, "Wrong light curve")
    if g["time_scale"] != "tdb" or [x for x in lines if x.startswith("# time:")] != [
            "# time: bjd TDB, jd UTC"]:
        return "undeclared_or_incompatible_clock"
    if "# quality_version: Q5" not in lines:
        return "unknown_quality_version"
    return inputs, g["columns"], csv.DictReader(x for x in lines if not x.startswith("#"))


def extract(root, doc, source, digest, code):
    pair = paired_inputs(root, doc, source)
    if isinstance(pair, str):
        return pair
    inputs, g, rows = pair
    parts = defaultdict(list)
    counts = Counter()
    cameras = {}

    def add(band, t, mag, error, segment):
        if t is None or mag in (None, "") or error in (None, ""):
            counts["missing"] += 1
            return
        t, mag, error = float(t), float(mag), float(error)
        if not (2400000 < t < 2500000 and math.isfinite(mag) and 0 < error < 0.1):
            counts["invalid_or_noisy"] += 1
            return
        parts[band].append((t - BJD0, mag, error, segment))

    cols = ("transit_id", "bjd_tdb_g", "g_mag", "g_mag_err", "q_g", "g_n_obs")
    seen = set()
    for key, t, m, e, quality, n in zip(*(g[k] for k in cols), strict=True):
        require(key and key not in seen, "Ambiguous Gaia transit")
        seen.add(key)
        if quality == 0 and n and n > 0:
            add("Gaia G", t, m, e, 0)
        else:
            counts["gaia_flag"] += 1

    seen.clear()
    for r in rows:
        require(None not in r and None not in r.values(), "Malformed ground data")
        key = (r["camera"], r["image_num"])
        require(all(key) and key not in seen, "Ambiguous ground exposure")
        seen.add(key)
        if r["band"] not in ("g", "V") or r["quality"] != "0":
            counts["ground_flag_or_band"] += 1
        elif r["detected"] == "0":
            counts["ground_nondetection"] += 1
        else:
            require(r["detected"] == "1", "Unknown detection flag")
            segment = (r["camera"], r["field"], r["aperture"])
            idx = cameras.setdefault(segment, len(cameras))
            add("ASAS-SN " + r["band"], r["bjd"], r["mag"], r["mag_err"], idx)

    arrays, baselines = [], {}
    for band, values in parts.items():
        # Do not count two unresolved samples from one segment as independent.
        multiplicity = Counter((t, s) for t, _, _, s in values)
        kept = [v for v in values if multiplicity[v[0], v[3]] == 1]
        counts["ambiguous_times"] += len(values) - len(kept)
        if not kept:
            continue
        t, mag, e, s = np.array(sorted(kept)).T
        baseline = float(np.median(mag))
        baselines[band] = baseline
        flux = np.exp(-LOG_SCALE * (mag - baseline))
        arrays.append(np.stack((t, flux - 1, LOG_SCALE * e * flux, s)))
    if "Gaia G" not in baselines or len(arrays) < 2:
        return "no_clean_pair"
    meta = dict(report=digest, inputs=inputs, extractor=code, periods=[],
                bands=list(baselines), baseline_mag=baselines, time="BJD(TDB)-2454833 d",
                camera_field_aperture=list(cameras), simultaneous_cameras=True,
                omitted=dict(counts), samples=[a.shape[1] for a in arrays])
    return store.encode(meta, np.hstack(arrays))


def import_rows(root, db, *, cap, code, room, limit=None):
    page = db.execute("pragma page_size").fetchone()[0]
    if db.execute(f"pragma max_page_count={cap // page}").fetchone()[0] > cap // page:
        raise ValueError("Existing store exceeds configured ceiling")
    db.execute("pragma temp_store=memory")
    db.execute("""create table if not exists measurements(
        object_key text primary key, revision text not null, metadata text not null,
        data blob not null, checksum text not null)""")
    station = root / "station"
    with snapshot(station / "index.db") as src:
        work = src.execute("""select target,digest from lab_result
            where lane='Fading' order by digest""").fetchall()
    stats = Counter(written=0, unchanged=0)
    stop = "complete"
    for source, digest in work:
        key = store.sha(("fading-v1/DR4/" + source).encode())
        revision = store.sha(store.encoded([digest, code]).encode())
        old = db.execute("select revision from measurements where object_key=?", (key,)).fetchone()
        if old == (revision,):
            stats["unchanged"] += 1
            continue
        doc = report(station / "lab", digest)
        if not (doc["evidence"].get("gaia") and doc["evidence"].get("asas_sn")):
            stats["no_pair"] += 1
            continue
        data = extract(root, doc, source, digest, code)
        if isinstance(data, str):
            stats[data] += 1
            continue
        if not room():
            stop = "archive pressure"
            break
        try:
            with db:
                db.execute("""insert into measurements values(?,?,?,?,?) on conflict(object_key)
                    do update set revision=excluded.revision, metadata=excluded.metadata,
                    data=excluded.data, checksum=excluded.checksum""", (key, revision, *data))
        except sqlite3.OperationalError as err:
            if err.sqlite_errorcode != sqlite3.SQLITE_FULL:
                raise
            stop = "store full"
            break
        stats["written"] += 1
        if stats["written"] == limit:
            stop = "batch limit"
            break
    return dict(stop=stop, **stats, db_bytes=db.execute("pragma page_count").fetchone()[0] * page)


def verify(db):
    total = Counter(objects=0)
    for _, curves, _ in store.records(db):
        total["objects"] += 1
        for name, t, *_ in curves:
            total[name] += len(t)
    return dict(total)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["probe", "ingest", "verify"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--cap-mib", default=128, type=int)
    args = parser.parse_args()
    if not 1 <= args.cap_mib <= 128 or (args.limit is not None and args.limit <= 0):
        parser.error("Set a positive batch size and 1–128 MiB capacity")
    root = args.root.resolve(strict=True)
    out = root / "station/joint/fading.sqlite"
    if args.action == "verify":
        print(store.encoded(verify(out)))
        return
    os.umask(0o077)
    sys.path.insert(0, str(HERE.parents[1] / "station"))
    from archive_space import archive_has_room
    probe = args.action == "probe"

    def room():
        return probe or archive_has_room(root, bulk=True)

    if not room():
        print(store.encoded(dict(stop="archive pressure", written=0)))
        return
    if not probe:
        out.parent.mkdir(mode=0o700, exist_ok=True)
    code = {f: store.sha((HERE / f).read_bytes()) for f in ("fading_store.py", "store.py", "overlap.py")}
    code["numpy"] = np.__version__
    with closing(sqlite3.connect(":memory:" if probe else out)) as db:
        stats = import_rows(root, db, cap=args.cap_mib * store.MIB, code=code, room=room,
                            limit=args.limit or (1 if probe else None))
        print(store.encoded(dict(stats, checked=verify(db))))


if __name__ == "__main__":
    main()
