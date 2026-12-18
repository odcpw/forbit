"""Anonymous MIT QLP full-frame coverage audit and bounded historical photometry.

Run inventory first. Only an explicit ingest fetches light curves. For the
retired sample, never combine this reduction with other TESS measurements.
"""

import argparse
from collections import Counter
from contextlib import closing
from datetime import UTC, datetime
import fcntl
import io
import json
import math
import os
from pathlib import Path
import sqlite3
import sys
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
JOINT = HERE.parent / "joint"
sys.path[:0] = [str(JOINT), str(HERE.parents[1] / "station")]
from archive_space import archive_has_room
from overlap import snapshot
from store import MIB, SCHEMA, decode, encode, encoded, sha

BASE = "https://archive.stsci.edu/hlsps/qlp/"
# Restrict to the first three historical QLP releases with known columns.
# Later deliveries include version changes and timing corrections.
SECTORS = range(1, 56)
ARCSEC = np.pi / 648000
CAP = 128 * MIB


def utc():
    return datetime.now(UTC).isoformat(timespec="seconds")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def download(url, maximum):
    with urlopen(
        Request(url, headers={"User-Agent": "fOrbit/1 QLP research"}), timeout=60
    ) as f:
        length = int(f.getheader("Content-Length", "0"))
        require(
            f.status == 200 and 0 < length <= maximum, "Missing or excessive length"
        )
        blob = f.read(length + 1)
        require(len(blob) == length, "Incomplete response")
        return blob


def xyz(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))


def targets(station):
    """Use only pre-census Kepler screens. Exclude all scheduled, sealed or measured TESS hosts."""
    audit = json.loads((JOINT / "overlap.json").read_bytes())
    with snapshot(station / "joint/measurements.sqlite") as db:
        known = {str(k) for (k,) in db.execute("select kic from roster")}
    held = set()
    with snapshot(station / "reservoir/analysis.sqlite") as db:
        held.update(
            str(k) for (k,) in db.execute("select k from blind where doc is null")
        )
    with snapshot(station / "reservoir/comparison.sqlite") as db:
        held.update(
            str(k)
            for (k,) in db.execute("""select k from hosts where record is null
              or (eligible=1 and not exists(select 1 from final))""")
        )
    with snapshot(station / "index.db") as db:
        held.update(
            str(k)
            for (k,) in db.execute(
                "select kic from sealed_test union select kic from predictions"
            )
        )
        held.update(
            str(k)
            for (k,) in db.execute("""select distinct substr(name,5)
              from records join checks using(id) where source='kepler' and name like 'KIC %'
              and kind in ('tess','tess_gpu')""")
        )
        rows = db.execute(
            """select s.kic,s.id,a.ra,a.dec,v.points,v.digest
            from screens s join visits v using(kic) join stars a using(kic)
            where s.trials>0 and v.sectors>0 and unixepoch(v.stamp)<unixepoch(?)
             and unixepoch(s.stamp)<unixepoch(?) order by s.kic""",
            (audit["start_utc"],) * 2,
        ).fetchall()
    files = {
        p.stem
        for p in (station / "shortlist").iterdir()
        if p.suffix in (".fits", ".k1")
    }
    return {
        str(k): dict(
            kic=str(k),
            screen=sid,
            ra=ra,
            dec=dec,
            visit=visit,
            alternative=str(k) in known,
        )
        for k, sid, ra, dec, n, visit in rows
        if (str(k) in known or (str(k) not in held and sid not in files and n == 0))
    }


def index_sector(blob, sector, chosen, stations):
    require(
        blob.split(b"\n", 1)[0].strip().upper() == b"#TIC_ID,RA,DEC",
        "Unexpected target-list header",
    )
    catalog = np.loadtxt(io.BytesIO(blob), delimiter=",", skiprows=1, dtype="i8,f8,f8")
    tic, ra, dec = (catalog["f" + str(i)] for i in range(3))
    require(
        len(tic) > 50000
        and np.all(
            (tic > 0) & (tic < 10**16) & (ra >= 0) & (ra < 360) & (abs(dec) <= 90)
        ),
        "Invalid or partial QLP coordinates",
    )
    unique, count = np.unique(tic, return_counts=True)
    duplicate = set(unique[count > 1])
    coords = xyz(ra, dec)
    hosts = xyz(*zip(*[(v["ra"], v["dec"]) for v in chosen.values()]))
    distances, idx = cKDTree(coords).query(hosts, k=2)
    nearby = stations.query(coords[idx[:, 0]], k=2)[0][:, 1]
    hits = []
    for row, (sep, other), second, i in zip(
        chosen.values(), distances, nearby, idx[:, 0], strict=True
    ):
        if sep > 2 * ARCSEC or min(other, second) < 21 * ARCSEC or tic[i] in duplicate:
            continue
        hits.append(
            dict(
                row,
                sector=sector,
                tic=int(tic[i]),
                tic_ra=float(ra[i]),
                tic_dec=float(dec[i]),
                arcsec=float(sep / ARCSEC),
            )
        )
    return hits, len(tic)


def inventory(db, root, sectors):
    station = root / "station"
    chosen = targets(station)
    require(chosen, "Empty target pool")
    out = {}
    with snapshot(station / "index.db") as index:
        coords = index.execute("select ra,dec from stars").fetchall()
    stars = cKDTree(xyz(*zip(*coords)))
    for sector in sectors:
        old = db.execute(
            "select summary from lists where sector=?", (sector,)
        ).fetchone()
        if old:
            out[sector] = json.loads(old[0])
            continue
        require(archive_has_room(root, bulk=True), "Archive pressure")
        url = BASE + f"target_lists/s{sector:04}.csv"
        data = download(url, 112 * MIB)
        rows, total = index_sector(data, sector, chosen, stars)
        digest = sha(data)
        summary = dict(
            source=url,
            bytes=len(data),
            list_sha256=digest,
            stamp=utc(),
            stars=total,
            eligible=sum(not r["alternative"] for r in rows),
            alternative_only=sum(r["alternative"] for r in rows),
        )
        require(archive_has_room(root, bulk=True), "Archive pressure")
        with db:
            db.execute("insert into lists values(?,?)", (sector, encoded(summary)))
            db.executemany(
                "insert into matches values(?,?,?,?)",
                ((r["kic"], sector, int(r["alternative"]), encoded(r)) for r in rows),
            )
        out[sector] = summary
    return dict(sectors=out)


def product(row):
    sector = f"s{row['sector']:04}"
    tic = f"{row['tic']:016}"
    parts = "/".join(tic[i : i + 4] for i in range(0, 16, 4))
    return BASE + f"{sector}/{parts}/hlsp_qlp_tess_ffi_{sector}-{tic}_tess_v01_llc.fits"


def reduce(blob, row):
    require(len(blob) % 2880 == 0, "Incomplete FITS")
    with fits.open(io.BytesIO(blob), memmap=False) as h:
        h.verify("exception")
        a, b = h[0].header, h[1].header
        require(
            a["ORIGIN"] == "MIT/QLP"
            and a["TELESCOP"] == "TESS"
            and a["SECTOR"] == row["sector"]
            and h[1].name == "LIGHTCURVE"
            and a["TICID"] == b["TICID"] == row["tic"],
            "Identity mismatch",
        )
        offset = np.linalg.norm(
            xyz(a["RA_OBJ"], a["DEC_OBJ"]) - xyz(row["tic_ra"], row["tic_dec"])
        )
        require(offset < 0.1 * ARCSEC, "Position mismatch")
        require(
            b["TIMESYS"] == "TDB"
            and b["TIMEREF"] == "SOLARSYSTEM"
            and b["TIMEUNIT"] == "d"
            and b["BJDREFI"] == 2457000
            and b["BJDREFR"] == 0
            and b.get("BJDREFF", 0) == 0
            and b.get("TIMEZERO", 0) == 0,
            "Unexpected TESS clock",
        )
        for unit in h[:2]:
            for key, test in [
                ("CHECKSUM", unit.verify_checksum),
                ("DATASUM", unit.verify_datasum),
            ]:
                if key in unit.header:
                    require(test() == 1, "Failed FITS integrity check")
        arr = h[1].data
        t, f, e = (
            arr[col].astype(float) for col in ("TIME", "KSPSAP_FLUX", "KSPSAP_FLUX_ERR")
        )
        flags = arr["QUALITY"]
        ok = (flags == 0) & np.isfinite(t + f + e) & (e > 0) & (f > 0)
        require(
            ok.sum() >= 80
            and np.all(np.diff(t[ok]) > 0)
            and np.unique(arr["CADENCENO"][ok]).size == ok.sum(),
            "Insufficient or repeated cadences",
        )
        median = float(np.median(f[ok]))
        curve = np.array(
            [
                t[ok] + (b["BJDREFI"] - 2454833),
                f[ok] / median - 1,
                e[ok] / median,
                np.full(ok.sum(), a["SECTOR"]),
            ]
        )
        info = dict(
            camera=int(a["CAMERA"]),
            ccd=int(a["CCD"]),
            samples=[curve.shape[1]],
            rows=len(t),
            rejected_quality=int((flags != 0).sum()),
            median=median,
            source_clock="BJD_TDB-2457000",
            output_clock="BJD_TDB-2454833",
            bands=["T"],
            filter="QUALITY=0, finite positive KSPSAP flux and error",
        )
        return info, curve


def ingest(db, root, limit):
    station = root / "station"
    chosen = targets(station)
    rows = {}
    for (
        text,
        summary,
    ) in db.execute("""select m.data,l.summary from matches m join lists l using(sector)
        where m.alternative=0 order by m.sector,m.kic"""):
        row = json.loads(text)
        k = row["kic"]
        if k not in chosen or any(chosen[k][f] != row[f] for f in chosen[k]):
            continue
        rows.setdefault(k, dict(row, catalog=json.loads(summary)))
    stats = Counter()
    order = sorted(rows, key=lambda k: sha(("qlp-v1/" + k).encode()))
    require(order, "No eligible historical matches. Run inventory first.")
    for k in order[:limit]:
        if db.execute("select 1 from measurements where kic=?", (k,)).fetchone():
            stats["unchanged"] += 1
            continue
        require(archive_has_room(root, bulk=True), "Archive pressure")
        row = rows[k]
        with snapshot(station / "index.db") as index:
            record = index.execute(
                "select doc from screens where id=? and kic=?", (row["screen"], k)
            ).fetchone()
        require(
            record and sha(encoded(json.loads(record[0])).encode()) == row["screen"],
            "Changed screen",
        )
        periods = json.loads(record[0])["result"].get("primary", {}).get("peaks", [])
        url = product(row)
        try:
            data = download(url, 2 * MIB)
        except HTTPError as exc:
            if exc.code != 404:
                raise
            stats["missing"] += 1
            continue
        stats["bytes_read"] += len(data)
        try:
            details, curve = reduce(data, row)
        except (KeyError, ValueError, OSError) as exc:
            stats["held_" + type(exc).__name__] += 1
            continue
        meta = dict(
            row,
            **details,
            periods=periods,
            url=url,
            sha256=sha(data),
            bytes=len(data),
            accessed=utc(),
            reducer=sha(Path(__file__).read_bytes()),
        )
        item = encode(meta, curve)
        require(archive_has_room(root, bulk=True), "Archive pressure")
        key = sha(("watch-v1/" + row["screen"]).encode())
        with db:
            db.execute(
                "insert into measurements values(?,?,?,?,?,?)",
                (k, key, meta["sha256"], *item),
            )
        stats["written"] += 1
        time.sleep(0.35)
    return dict(ordered_targets=len(order), **stats)


def verify(db):
    counts = Counter()
    tics = set()
    for k, key, revision, text, blob, checksum in db.execute(
        "select * from measurements"
    ):
        curves, _ = decode(text, blob, checksum)
        meta = json.loads(text)
        require(
            meta["kic"] == k
            and revision == meta["sha256"]
            and product(meta) == meta["url"]
            and meta["tic"] not in tics
            and not meta["alternative"]
            and len(curves) == 1
            and key == sha(("watch-v1/" + meta["screen"]).encode())
            and curves[0][0] == "T"
            and np.all(curves[0][4] == meta["sector"]),
            "Invalid or duplicate QLP record",
        )
        tics.add(meta["tic"])
        counts["measurements"] += len(curves[0][1])
        counts["original_bytes"] += meta["bytes"]
    return dict(targets=len(tics), **counts)


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("inventory", "ingest", "verify"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--sectors", default="14")
    parser.add_argument("--limit", type=int, default=16)
    args = parser.parse_args()
    sectors = sorted({int(i) for i in args.sectors.split(",")})
    require(
        1 <= len(sectors) <= 3 and all(x in SECTORS for x in sectors),
        "Choose up to three sectors from 1 to 55",
    )
    require(1 <= args.limit <= 128, "Choose 1 to 128 targets")
    root = args.root.resolve(strict=True)
    dest = root / "station/joint/qlp.sqlite"
    if args.action == "verify":
        with snapshot(dest) as db:
            result = verify(db)
    else:
        require(archive_has_room(root, bulk=True), "Archive pressure")
        with (
            dest.with_suffix(".lock").open("a") as lock,
            closing(sqlite3.connect(dest)) as db,
        ):
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            pages = CAP // db.execute("pragma page_size").fetchone()[0]
            require(
                db.execute(f"pragma max_page_count={pages}").fetchone()[0] <= pages,
                "Over QLP cap",
            )
            db.execute("pragma temp_store=memory")
            db.execute(SCHEMA)
            db.execute(
                "create table if not exists lists(sector integer primary key,summary text)"
            )
            db.execute("""create table if not exists matches(
                kic text,sector int,alternative int,data text, primary key(kic,sector))""")
            if args.action == "inventory":
                result = inventory(db, root, sectors)
            else:
                result = ingest(db, root, args.limit)
                result["checked"] = verify(db)
    print(encoded(dict(result, db_bytes=dest.stat().st_size)))


if __name__ == "__main__":
    main()
