"""Historical TESSCut pilot, selected without measuring signal strengths.

Use the station environment. Only the private development DB is modified.
"""

import argparse
from collections import Counter
import fcntl
import io
import json
import os
from pathlib import Path
import sqlite3
import sys
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
import zipfile
import zlib

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "joint"), str(HERE.parents[1] / "station")]
import store
import stitched
from archive_space import archive_has_room

MIB = 2**20
MAX_PRODUCT = 24 * MIB
MAX_DB = 256 * MIB
MAX_TRAFFIC = 512 * MIB
LIMIT = 24


def excluded(root):
    base = root / "station"
    with store.snapshot(base / "index.db") as db:
        reserved = {
            str(k)
            for (k,) in db.execute(
                "select kic from sealed_test union select kic from predictions"
            )
        }
        reserved.update(
            str(k)
            for (
                k,
            ) in db.execute("""select substr(name,5) from records join checks using(id)
                where kind in ('tess','tess_gpu') and name like 'KIC %'""")
        )
    for label, query in [
        ("analysis", "select k from blind where doc is null"),
        (
            "comparison",
            "select k from hosts where record is null or (eligible=1 and not exists(select 1 from final))",
        ),
    ]:
        with store.snapshot(base / f"reservoir/{label}.sqlite") as db:
            reserved.update(str(k) for (k,) in db.execute(query))
    return reserved


def plan(root):
    import monitor

    base = root / "station"
    blocked = excluded(root)
    audit = json.loads((HERE.parent / "joint/overlap.json").read_bytes())
    with store.snapshot(base / "index.db") as db:
        db.row_factory = sqlite3.Row
        records = db.execute(
            """select s.kic, s.id, v.digest from screens s join visits v using(kic)
            join watchlist w using(kic)
            where v.points=0 and v.sectors>0 and s.trials>0 and w.urgent<10
            and s.promoted=0 and unixepoch(v.stamp)<unixepoch(?) and unixepoch(s.stamp)<unixepoch(?)""",
            (audit["start_utc"],) * 2,
        ).fetchall()
        entries = []
        for k, sid, digest in sorted(
            records, key=lambda r: store.sha(("ffi-20261218/" + str(r[0])).encode())
        ):
            if k in blocked or not stitched.available(
                base / "shortlist" / (sid + ".fits")
            ):
                continue
            report = store.report(base / "watch", digest)
            if set(report["inputs"]) != {"manifest"} or str(report["info"]["kic"]) != k:
                continue
            early = sorted(set(report["available"]) & {14, 15})
            late = sorted(set(report["available"]) & {40, 41})
            if not early or not late:
                continue
            info = monitor.info_for(db, k)
            keep = {key: info[key] for key in ("kic", "ra", "dec", "neighbors")}
            if any(
                np.hypot(
                    (info["ra"] - row["info"]["ra"]) * np.cos(np.deg2rad(info["dec"])),
                    info["dec"] - row["info"]["dec"],
                )
                < 0.1
                for row in entries
            ):
                continue
            entries.append(
                dict(
                    screen=sid,
                    visit=digest,
                    info=keep,
                    sectors=[
                        early[len(entries) % len(early)],
                        late[len(entries) % len(late)],
                    ],
                )
            )
            if len(entries) == LIMIT:
                break
    return entries


def endpoint(info, sector):
    return f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={info['ra']:.6f}&dec={info['dec']:.6f}&x=9&y=9&units=px&sector={sector}"


def validate(blob, info, sec):
    import monitor

    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        members = [f for f in z.infolist() if f.filename.endswith(".fits")]
        if len(members) != 1 or members[0].file_size > 100 * MIB:
            raise ValueError("unexpected cutout members")
        with fits.open(io.BytesIO(z.read(members[0]))) as h:
            hdr = h[1].header
            if (
                int(h[0].header["SECTOR"]) != sec
                or int(hdr["BJDREFI"]) != 2457000
                or hdr.get("BJDREFF", 0) != 0
                or hdr.get("BJDREFR", 0) != 0
                or hdr.get("TIMEZERO", 0) != 0
                or hdr.get("TIMEUNIT") != "d"
                or hdr.get("TIMEREF") != "SOLARSYSTEM"
                or hdr.get("TIMESYS") != "TDB"
                or h[1].data["FLUX"].shape[1:] != (9, 9)
            ):
                raise ValueError("sector, clock or dimensions")
    stats, curves = monitor.extract(io.BytesIO(blob), info)
    if stats.get("unresolved"):
        return "unresolved", None
    if not curves or "target" not in curves:
        return "no_target_fit", None
    return "usable", curves["target"]


def fetch(db, root, roster):
    import common

    blocked = excluded(root)
    stats = Counter()
    for entry in roster:
        sid, info = entry["screen"], entry["info"]
        if info["kic"] in blocked:
            stats["new_reservation"] += 1
            continue
        for sec in entry["sectors"]:
            if db.execute(
                "select 1 from products where sid=? and sector=?", (sid, sec)
            ).fetchone():
                stats["unchanged"] += 1
                continue
            if not archive_has_room(root, bulk=True):
                return dict(stats, stop="archive pressure")
            spent = db.execute("select coalesce(sum(bytes),0) from traffic").fetchone()[
                0
            ]
            if spent + MAX_PRODUCT > MAX_TRAFFIC:
                return dict(stats, stop="transfer limit")
            if (
                db.execute("pragma page_count").fetchone()[0]
                * db.execute("pragma page_size").fetchone()[0]
                + MAX_PRODUCT
                > MAX_DB
            ):
                return dict(stats, stop="storage limit")
            url = endpoint(info, sec)
            # Charge the maximum first. Interrupted transfers cannot refill the budget.
            with db:
                op = db.execute(
                    "insert into traffic(bytes) values(?)", (MAX_PRODUCT,)
                ).lastrowid
            try:
                with (
                    common.archive_budget(url),
                    urlopen(
                        Request(url, headers={"User-Agent": "fOrbit/1.0 research"}),
                        timeout=75,
                    ) as reply,
                ):
                    blob = reply.read(MAX_PRODUCT)
                    if len(blob) >= MAX_PRODUCT or reply.status != 200:
                        raise ValueError("transfer limit or response")
                status, _ = validate(blob, info, sec)
                if not archive_has_room(root, bulk=True):
                    return dict(stats, stop="archive pressure")
                digest = store.sha(blob)
                with db:
                    db.execute(
                        "insert into products values(?,?,?,?,?,?)",
                        (sid, sec, url, digest, status, zlib.compress(blob, 1)),
                    )
                    db.execute(
                        "update traffic set bytes=? where rowid=?", (len(blob), op)
                    )
                stats[status] += 1
            except HTTPError as e:
                return dict(stats, stop="HTTP " + str(e.code))
            except (URLError, TimeoutError) as e:
                return dict(stats, stop=type(e).__name__)
    return dict(stats, stop="complete")


def records(db, root, roster, stats):
    """Recheck source bytes before pairing. Keep missing and unresolved visits in the counts."""
    blocked = excluded(root)
    for entry in roster:
        sid, info = entry["screen"], entry["info"]
        if info["kic"] in blocked:
            raise ValueError("Reservation changed since cutout selection")
        visits = []
        for sec in entry["sectors"]:
            row = db.execute(
                "select url,digest,status,raw from products where sid=? and sector=?",
                (sid, sec),
            ).fetchone()
            if not row:
                stats["missing"] += 1
                continue
            url, digest, status, packed = row
            d = zlib.decompressobj()
            blob = d.decompress(packed, MAX_PRODUCT)
            if (
                not d.eof
                or d.unused_data
                or store.sha(blob) != digest
                or url != endpoint(info, sec)
            ):
                raise ValueError("changed product")
            state, curve = validate(blob, info, sec)
            if state != status:
                raise ValueError("extraction changed")
            stats[status] += 1
            if curve is not None:
                visits.append(curve)
        if not visits:
            continue
        with store.snapshot(root / "station/index.db") as src:
            doc = json.loads(
                src.execute("select doc from screens where id=?", (sid,)).fetchone()[0]
            )
        raw = stitched.read(root / "station/shortlist" / (sid + ".fits"))
        if (
            store.sha(store.encoded(doc).encode()) != sid
            or store.sha(raw) != doc["inputs"]["curve"]["sha256"]
            or str(doc["result"]["kic"]) != info["kic"]
        ):
            raise ValueError("changed primary")
        import monitor

        with fits.open(io.BytesIO(raw)) as h:
            first = store.measured([monitor.transit.series(h[1].data, "observed")])
        second = store.measured(visits)
        stats["paired"] += 1
        stats["two_visits"] += int(len(visits) > 1)
        stats["T_samples"] += len(second[0])
        yield (
            store.sha(("watch-v1/" + sid).encode()),
            [(name, *a, None, None) for name, a in [("K", first), ("T", second)]],
            doc["result"]["primary"]["peaks"],
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["plan", "fetch", "verify"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--seal")
    args = parser.parse_args()
    os.umask(0o077)
    root = args.root.resolve(strict=True)
    os.environ["FORBIT_HOME"] = str(root)
    folder = root / "station/joint"
    dest = folder / "pixels18.json"
    if args.action == "plan":
        if not archive_has_room(root, bulk=True):
            raise SystemExit("archive pressure")
        roster = plan(root)
        payload = store.encoded(roster).encode()
        with dest.open("xb") as handle:
            handle.write(payload)
        print(len(roster), store.sha(payload))
        return
    payload = dest.read_bytes()
    if not args.seal or store.sha(payload) != args.seal:
        raise ValueError("Wrong pilot manifest")
    roster = json.loads(payload)
    path = folder / "pixels18.sqlite"
    if args.action == "verify":
        stats = Counter()
        with store.snapshot(path) as db:
            for _ in records(db, root, roster, stats):
                pass
            stats["transfer_debit"] = db.execute(
                "select sum(bytes) from traffic"
            ).fetchone()[0]
        print(store.encoded(dict(stats, db_bytes=path.stat().st_size)))
        return
    with (folder / "pixels18.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if not archive_has_room(root, bulk=True):
            raise SystemExit("archive pressure")
        db = sqlite3.connect(path)
        db.execute(
            f"pragma max_page_count={MAX_DB // db.execute('pragma page_size').fetchone()[0]}"
        )
        db.execute(
            "create table if not exists products(sid text,sector int,url text unique,digest text unique,status text,raw blob,primary key(sid,sector))"
        )
        db.execute("create table if not exists traffic(bytes int)")
        print(store.encoded(fetch(db, root, roster)))
        db.close()


if __name__ == "__main__":
    main()
