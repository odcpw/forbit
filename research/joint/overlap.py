"""Read-only census of complementary observations at a station. No ranking or target output."""

import argparse
import hashlib
import json
import math
import re
import sqlite3
import zlib
from collections import Counter
from contextlib import contextmanager
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


@contextmanager
def snapshot(path):
    db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True, timeout=5)
    try:
        db.execute("pragma temp_store=memory")
        db.execute("pragma query_only=on")
        db.execute("begin")
        yield db
    finally:
        db.close()


def report(directory, digest):
    if not re.fullmatch("[a-f0-9]{64}", digest):
        raise ValueError("Invalid report key")
    doc = json.loads((directory / (digest + ".json")).read_bytes())
    data = json.dumps(doc, sort_keys=True, allow_nan=False).encode()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Changed report")
    return doc


def sectors(doc):
    """Target-specific noise estimate signals a successful fit. 'used' alone could be a neighbour."""
    return [
        s for s in doc["result"]["sectors"]
        if s["used"] > 0 and (s.get("target_noise") or 0) > 0 and not s.get("unresolved")
        and all(s.get(k) is not None and math.isfinite(s[k]) for k in ("start", "end"))
        and s["end"] > s["start"]
    ]


def watch(db, station, searched):
    rows = db.execute("select kic,digest,sectors,points from visits").fetchall()
    bins = Counter()
    clean, samples, manifest = set(), set(), []
    timed = Counter()
    for k, digest, count, points in rows:
        if k not in searched:
            continue
        if not points:
            bins["listed_without_points" if count else "no_sector"] += 1
            continue
        samples.add(k)
        doc = report(station / "watch", digest)
        if str(doc["info"]["kic"]) != str(k) or points != sum(s["used"] for s in doc["result"]["sectors"]):
            raise ValueError("Mismatched visit")
        good = sectors(doc)
        if not good:
            bins["no_unflagged_target_fit"] += 1
            continue
        clean.add(k)
        manifest.append(digest)
        dates = {s["sector"]: s["start"] for s in good}
        if len(dates) != len(good):
            raise ValueError("Repeated sector")
        span = max(dates.values()) - min(dates.values())
        bins["one" if len(good) == 1 else "multi_under_year" if span < 365 else "multi_year"] += 1
        events = doc["result"].get("events", {}).get("target", [])
        cycles = {e["cycle"] for e in events if e["quarter"] in dates and e.get("depth_ppm") is not None}
        timed["at_least_one_cycle"] += bool(cycles)
        timed["two_distinct_cycles"] += len(cycles) >= 2
    bins["absent"] = len(searched) - sum(bins.values())
    # CPU follow-up records have their own run hashes. A screen digest cannot join these.
    aperture = {name[4:] for name, in db.execute("""
        select distinct name from records join checks using(id)
        where source='kepler' and kind in ('tess','tess_gpu') and name like 'KIC %'
        and json_extract(summary,'$.points') > 0""")} & searched
    return dict(
        disjoint=dict(bins), watch_any=len(samples), unflagged_target=len(clean),
        **timed, other_aperture_checks=len(aperture), additional_aperture_only=len(aperture - samples),
        paired_any=len(aperture | samples),
        watch_set_sha256=hashlib.sha256("".join(sorted(manifest)).encode()).hexdigest(),
    )


def lab(db, station):
    matched, history, optical = set(), set(), set()
    counts = Counter()
    for lane, digest in db.execute("""
            select lane,digest from lab_result where lane in ('Fading','Infrared')"""):
        ev = report(station / "lab", digest)["evidence"]
        counts[lane + "_reports"] += 1
        if lane == "Infrared":
            if ev.get("counterpart"):
                key = ev["counterpart"]["source_id"]
                matched.add(key)
                if ev.get("monitoring", {}).get("months", 0) >= 3:
                    history.add(key)
        elif ev.get("gaia") and ev.get("asas_sn"):
            counts["both_light_curves"] += 1
            g, a = ev["gaia"]["g"], ev["asas_sn"]
            if min(g["nights"], a["nights"]) >= 15:
                counts["both_15_nights"] += 1
                if max(g["first"], a["first"]) <= min(g["last"], a["last"]):
                    optical.add(ev["row"]["source_id"])
    return dict(**counts, overlapping_baselines=len(optical), ir_counterparts=len(matched),
                ir_three_months=len(history), dr4_common=len(history & optical))


def colours(db, gaia):
    entries, linked = db.execute("""
        select sum(json_extract(info,'$.objects')),sum(json_extract(info,'$.linked'))
        from visits where role in ('fit','explore')""").fetchone()
    ids = {n.removeprefix("Gaia DR3:") for n, in db.execute(
        "select distinct name from aliases where name like 'Gaia DR3:%'")}
    counts = Counter()
    for blob, in db.execute("select events from history"):
        events = json.loads(zlib.decompress(blob))
        bands = {e["band"] for e in events if e.get("value") is not None
                 and math.isfinite(e["value"]) and (e.get("error") or 0) > 0}
        counts["dated_rows"] += 1
        counts["rows_with_flux_and_error"] += bool(bands)
        counts["spherex_and_wise"] += "SPHEREx" in bands and bool({"W1", "W2"} & bands)
    return dict(open_entries=entries, linked_entries=linked, **counts, dr3_ids=len(ids),
                dr3_searched_overlap=len(gaia & ids))


def positions(db, stars):
    """Sky proximity is a lead only. Never attach a position-only match to another detector."""
    def xyz(rows):
        a, d = np.radians(np.asarray(rows, dtype=float).reshape((-1, 2))).T
        return np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))

    tree = cKDTree(xyz(stars))
    result = {}
    for feed in ("ztf", "rubin", "k2"):
        if feed == "k2":
            q = """select json_extract(doc,'$.ra'),json_extract(doc,'$.dec')
                   from findings where kind='k2' and json_extract(doc,'$.ra') is not null"""
            rows = db.execute(q).fetchall()
        else:
            rows = db.execute("select ra,dec from objects where feed=?", (feed,)).fetchall()
        dist, index = tree.query(xyz(rows), distance_upper_bound=2*np.sin(np.deg2rad(1/3600)))
        result[feed] = dict(rows=len(rows), with_nearby_kepler=int(np.isfinite(dist).sum()),
                            distinct_nearest_kepler=len(set(index[np.isfinite(dist)])))
    result["station_ztf_rubin_pairs"] = db.execute(
        "select count(*) from findings where kind='pair'").fetchone()[0]
    return result


def audit(root):
    station = root / "station"
    result = dict(start_utc=datetime.now(UTC).isoformat(timespec="seconds"))
    with snapshot(station / "index.db") as db:
        rows = db.execute("""
            select s.kic,gaia,ra,dec from screens s left join coverage using(kic)
            left join stars using(kic) where trials>0""").fetchall()
        searched = {k for k, *_ in rows}
        gaia = {g[9:] for _, g, *_ in rows if g and re.fullmatch("Gaia DR3 [0-9]+", g)}
        stars = [(a, d) for _, _, a, d in rows if a is not None and d is not None]
        result.update(search_rows=len(rows), searched=len(searched), positions=len(stars), dr3_ids=len(gaia))
        result["tess"] = watch(db, station, searched)
        result["lab"] = lab(db, station)
        result["prediction_targets"] = db.execute("select count(distinct kic) from predictions").fetchone()[0]
        result["post_lock_sampled"] = db.execute("""
            select count(distinct kic) from predictions join outcomes using(id)
            where json_array_length(outcomes.doc,'$.events')>0""").fetchone()[0]
    for table, fn, values in (("colours", colours, gaia), ("context", positions, stars)):
        with snapshot(station / "reservoir" / (table + ".sqlite")) as db:
            result[table] = fn(db, values)
    result.update(end_utc=datetime.now(UTC).isoformat(timespec="seconds"))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path.cwd())
    print(json.dumps(audit(parser.parse_args().root), indent=2, sort_keys=True))
