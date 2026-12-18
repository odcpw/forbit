"""Private, bounded Kepler + TESS development archive. No downloads or raw file changes.

ingest ROOT adds or rebuilds retired pairs atomically. probe ROOT works in memory only.
records(db) yields key, [(band, BKJD, fractional flux, sigma, segment, dx, dy), ...], periods.
Segments are original quarters/sectors. The reductions supply no centroid series.
"""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import sqlite3
import sys
import zlib
from contextlib import closing, nullcontext
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from overlap import report, sectors, snapshot

MIB = 2**20
MAX_RAW = 128 * MIB
MAX_CURVE = 32 * MIB
SCHEMA = """create table if not exists measurements(
    kic text primary key, object_key text unique, revision text, metadata text,
    data blob not null, checksum text not null)"""


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def encoded(value):
    return json.dumps(value, sort_keys=True, allow_nan=False)


def read_input(root, item):
    from cutouts import _regular, _inflate, eligible

    digest = item["sha256"]
    if len(bytes.fromhex(digest)) != 32 or not 0 < item["bytes"] <= MAX_RAW:
        raise ValueError("Invalid input manifest")
    path = root / "raw" / digest
    try:
        _regular(path, MAX_RAW)
        raw = path.read_bytes()
    except FileNotFoundError:
        if not eligible(item):
            raise
        raw = _inflate(root / "packed-tess" / digest, item)
    if len(raw) != item["bytes"] or sha(raw) != digest:
        raise ValueError("Changed science input")
    return raw


def retired(station, output):
    """Match the station's pending-study exclusions. Never open protected measurements."""
    with snapshot(station / "reservoir/analysis.sqlite") as db:
        held = {str(k) for k, in db.execute("select k from blind where doc is null")}
    with snapshot(station / "reservoir/comparison.sqlite") as db:
        held.update(str(k) for k, in db.execute("""select k from hosts where record is null
                  or (eligible=1 and not exists(select 1 from final))"""))
    with snapshot(station / "index.db") as db:
        held.update(str(k) for k, in db.execute("select kic from sealed_test"))
        audit = json.loads((HERE / "overlap.json").read_bytes())
        output.execute("""create table if not exists roster(
            kic text primary key, visit text unique, screen text unique)""")
        work = output.execute("select * from roster order by visit").fetchall()
        if not work:
            candidates = db.execute("""select kic,v.digest,s.id from visits v join screens s using(kic)
                where v.points>0 and s.trials>0 and unixepoch(v.stamp)<unixepoch(?)
                and unixepoch(s.stamp)<unixepoch(?) order by v.digest""", (audit["start_utc"],)*2)
            work = [(str(k), v, sid) for k, v, sid in candidates if str(k) not in held
                    and sectors(report(station / "watch", v))]
    if sha("".join(v for _, v, _ in work).encode()) != audit["tess"]["watch_set_sha256"]:
        raise ValueError("Audit set changed. Do not substitute new observations.")
    if any(k in held for k, _, _ in work):
        raise ValueError("Study reservation changed")
    with output:
        output.executemany("insert or ignore into roster values(?,?,?)", work)
    return work


def measured(parts):
    a = np.hstack([arr[[0, 1, 2, 4]] for arr in parts])
    a = a[:, np.argsort(a[0], kind="stable")]
    repeat = np.diff(a[0]) == 0
    if np.any(repeat) and not np.array_equal(a[:, 1:][:, repeat], a[:, :-1][:, repeat]):
        raise ValueError("Conflicting duplicate exposure")
    a = a[:, np.r_[True, ~repeat]]
    a[1] -= 1
    return a


def reduce_pair(root, k, visit, sid, code):
    import monitor
    from astropy.io import fits

    doc = report(root / "station/watch", visit)
    good = sectors(doc)
    with snapshot(root / "station/index.db") as db:
        row = db.execute("select doc from screens where id=? and kic=?", (sid, k)).fetchone()
    if not row or sha(encoded(screen := json.loads(row[0])).encode()) != sid:
        raise ValueError("Screen changed")
    original = screen["result"]
    if str(doc["info"]["kic"]) != k or str(original["kic"]) != k or original["mode"] != "observed":
        raise ValueError("Identity mismatch")
    # Primary peaks were recorded before looking at late Kepler or TESS. Do not use
    # the winning refit, a chosen mask, or the watch ephemeris as period proposals.
    peaks = original["primary"]["peaks"]
    if not peaks or not all(np.isfinite(p) and p > 0 for p in peaks):
        raise ValueError("Invalid starting periods")
    inputs = doc["inputs"]
    raw = read_input(root, inputs["curve"])
    if sha(raw[:original["bytes"]]) != original["sha256"]:
        raise ValueError("Screen and watch curves differ")
    with fits.open(io.BytesIO(raw)) as h:
        if h[0].header["KEPLERID"] != int(k) or h[1].name != "LIGHTCURVE_STITCHED":
            raise ValueError("Wrong Kepler product")
        first = measured([monitor.transit.series(h[1].data, "observed")])
    parts = []
    names = ["curve"]
    for s in good:
        name = f"cut{s['sector']:04}"
        raw = read_input(root, inputs[name])
        stats, curves = monitor.extract(io.BytesIO(raw), doc["info"])
        if any(stats.get(f) != s.get(f) for f in ("sector", "start", "end", "unresolved", "target_noise")):
            raise ValueError("TESS quality changed")
        names.append(name)
        parts.append(curves["target"])
    second = measured(parts)
    meta = dict(screen=sid, visit=visit, periods=peaks, extractor=code,
                inputs={key: inputs[key] for key in names}, samples=[first.shape[1], second.shape[1]],
                quality=[{f: s.get(f) for f in ("sector", "start", "end", "target_noise", "unresolved")}
                         for s in good])
    return encode(meta, np.hstack((first, second)))


def encode(meta, a):
    # Shuffle like bytes together before compression. Preserve float64 times, values and noise.
    raw = np.ascontiguousarray(a, dtype="<f8").view("u1").reshape(-1, 8).T.tobytes()
    if len(raw) > MAX_CURVE:
        raise ValueError("Oversized measurement")
    text = encoded(meta)
    blob = zlib.compress(raw, 1)
    checksum = sha(text.encode() + raw)
    unpacked, _ = decode(text, blob, checksum)
    if not np.array_equal(a, np.hstack([r[1:5] for r in unpacked])):
        raise ValueError("Round trip failed")
    return text, blob, checksum


def decode(text, blob, checksum):
    d = zlib.decompressobj()
    raw = d.decompress(blob, MAX_CURVE + 1)
    if not d.eof or d.unused_data or len(raw) > MAX_CURVE or sha(text.encode() + raw) != checksum:
        raise ValueError("Damaged measurement")
    meta = json.loads(text)
    a = np.frombuffer(raw, "u1").reshape(8, -1).T.copy().view("<f8").reshape(4, -1)
    sizes = meta["samples"]
    names = meta.get("bands", ("K", "T"))
    if (not sizes or min(sizes) <= 0 or a.shape[1] != sum(sizes) or len(names) != len(sizes)
            or len(set(names)) != len(names) or not np.isfinite(a).all() or np.any(a[2] <= 0)):
        raise ValueError("Invalid photometry")
    result = []
    for name, data in zip(names, np.split(a, np.cumsum(sizes)[:-1], axis=1), strict=True):
        t, y, e, s = data
        if np.any(np.diff(t) < 0) or not np.array_equal(s, s.astype(np.int32)):
            raise ValueError("Invalid cadence or segment")
        if np.any(np.diff(t) == 0) and (not meta.get("simultaneous_cameras")
                or len(set(zip(t, s))) != len(t)):
            raise ValueError("Duplicate exposure")
        result.append((name, t, y, e, s.astype(np.int32), None, None))
    return result, meta["periods"]


def records(db):
    reader = nullcontext(db) if isinstance(db, sqlite3.Connection) else snapshot(Path(db))
    with reader as src:
        for key, text, blob, checksum in src.execute(
            "select object_key, metadata, data, checksum from measurements order by object_key"
        ):
            yield (key, *decode(text, blob, checksum))


def reduced(root, todo, code, workers):
    # Ordered commits and bounded in-flight work even on Python versions before 3.14.
    # Spawn avoids forking a process with writable SQLite handles.
    if workers == 1:
        for k, v, sid, rev in todo:
            yield k, sid, rev, reduce_pair(root, k, v, sid, code)
        return
    pending = deque()
    with ProcessPoolExecutor(workers, mp_context=get_context("spawn")) as pool:
        for k, v, sid, rev in todo:
            pending.append((k, sid, rev, pool.submit(reduce_pair, root, k, v, sid, code)))
            if len(pending) == workers:
                key, screen, revision, future = pending.popleft()
                yield key, screen, revision, future.result()
        for key, screen, revision, future in pending:
            yield key, screen, revision, future.result()


def ingest(root, out, limit, cap, memory, workers):
    from archive_space import archive_has_room
    import monitor

    station = root / "station"
    if not memory and not archive_has_room(root, bulk=True):
        return dict(stop="archive pressure", written=0)
    if not memory:
        out.parent.mkdir(mode=0o700, exist_ok=True)
    code = dict(versions=monitor.fb.versions(), hashes={
        p.name: sha(p.read_bytes()) for p in
        (Path(__file__), HERE / "overlap.py", Path(monitor.__file__), Path(monitor.transit.__file__))
    })
    stats = dict(stop="complete", written=0, unchanged=0)
    with closing(sqlite3.connect(":memory:" if memory else out)) as db:
        page = db.execute("pragma page_size").fetchone()[0]
        db.execute(f"pragma max_page_count={cap // page}")
        db.execute("pragma temp_store=memory")
        db.execute(SCHEMA)
        todo = []
        for k, visit, sid in retired(station, db):
            revision = sha(encoded([visit, sid, code]).encode())
            old = db.execute("select revision from measurements where kic=?", (k,)).fetchone()
            if old and old[0] == revision:
                stats["unchanged"] += 1
                continue
            todo.append((k, visit, sid, revision))
        for k, sid, revision, data in reduced(root, todo[:limit], code, workers):
            if not memory and not archive_has_room(root, bulk=True):
                stats["stop"] = "archive pressure"
                break
            key = sha(("watch-v1/" + sid).encode())
            try:
                with db:
                    db.execute("""insert into measurements values(?,?,?,?,?,?) on conflict(kic)
                        do update set revision=excluded.revision, metadata=excluded.metadata,
                        data=excluded.data, checksum=excluded.checksum""", (k, key, revision, *data))
            except sqlite3.OperationalError as err:
                if err.sqlite_errorcode != sqlite3.SQLITE_FULL:
                    raise
                stats["stop"] = "store full"
                break
            stats["written"] += 1
            if stats["written"] == limit:
                stats["stop"] = "batch limit"
                break
        stats["total"] = db.execute("select count(*) from measurements").fetchone()[0]
        stats["db_bytes"] = db.execute("pragma page_count").fetchone()[0] * page
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["probe", "ingest", "verify"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    parser.add_argument("--cap-mib", default=3072, type=int)
    args = parser.parse_args()
    root = args.root.resolve(strict=True)
    out = root / "station/joint/measurements.sqlite"
    if args.action == "verify":
        total = Counter()
        for _, curves, _ in records(out):
            total["objects"] += 1
            for name, t, *_ in curves:
                total[name] += len(t)
        print(encoded(dict(total)))
        return
    if args.limit is not None and args.limit <= 0 or not 1 <= args.cap_mib <= 3072:
        parser.error("Set a positive batch size and 1–3072 MiB capacity")
    os.umask(0o077)
    os.environ["FORBIT_HOME"] = str(root)
    sys.path.insert(0, str(HERE.parents[1] / "station"))
    probe = args.action == "probe"
    limit = args.limit or (1 if probe else None)
    print(encoded(ingest(root, out, limit, args.cap_mib * MIB, probe, args.workers)))


if __name__ == "__main__":
    main()
