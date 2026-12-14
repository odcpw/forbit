"""Small read-only snapshots for the flight display. No writes to search queues."""

from contextlib import closing
from functools import lru_cache
import json
import sqlite3
import time

import reservoir as store
import research_view
from common import utc


@lru_cache(maxsize=1)
def field():
    """Lightweight stellar context for the sky view, independent of survey status."""
    with closing(store.read(store.DB)) as c:
        return c.execute("""select round(ra,5),round(dec,5),round(mag,2)
                            from stars where 0<mag and mag<12 and ra>=0 and ra<360
                            and dec between -90 and 90 order by mag limit 14000""").fetchall()


def status(name):
    try:
        return json.loads((store.HOME / (name + ".json")).read_bytes())
    except (OSError, ValueError):
        return {}


def overview(c):
    now = time.time()
    since = utc(now - 3600)
    points = {}
    streams = {}

    def add(source, key, ra, dec, **fields):
        if ra is None or dec is None or not (0 <= ra < 360 and -90 <= dec <= 90):
            return
        uid = source + "-" + str(key)
        points.setdefault(
            uid, dict(uid=uid, source=source, name=str(key), ra=ra, dec=dec, **fields)
        )

    def kepler(row, tag=None):
        if row:
            add(
                "Kepler",
                row["name"],
                row["ra"],
                row["dec"],
                report=row["id"],
                status=tag or row["status"],
                period=row["period"],
                stamp=row["stamp"],
            )

    for k in ("8805426", "6271633", "7943535", "8462852"):
        kepler(
            c.execute(
                "select * from records where name=? order by stamp desc limit 1",
                ("KIC " + k,),
            ).fetchone(),
            "Pinned case",
        )
    for row in c.execute("""select 'KIC '||s.kic as name,r.id,s.ra,s.dec,r.stamp,
                  json_extract(r.doc,'$.result.period') period,json_extract(r.doc,'$.result.status') status
                  from screens r cross join stars s on s.kic=r.kic where r.trials>0 order by r.rowid desc limit 42"""):
        kepler(row)
    for row in c.execute(
        "select * from records where review=1 and source='kepler' order by stamp desc limit 12"
    ):
        kepler(row)
    for (
        sector,
        cam,
        ccd,
        ra,
        dec,
    ) in c.execute("""select sector,cam,ccd,json_extract(sky,'$[0][0]'),
        json_extract(sky,'$[0][1]') from tile_ref where sector=(select max(sector) from tile_ref)"""):
        add(
            "TESS",
            f"S{sector} · C{cam} CCD {ccd}",
            ra,
            dec,
            status="Image strip reference",
        )
    errors = []
    for name in ("ztf", "rubin"):
        s = status(name)
        streams[name] = s
        if not store.path(name).exists():
            continue
        try:
            with closing(store.read(store.path(name))) as db:
                s["hour"], s["recentObservation"], s["prompt"], s["undated"] = (
                    db.execute(
                        """select count(*),max(observed),
                    count(case when unixepoch(received)-unixepoch(produced) between 0 and 60 then 1 end),
                    count(case when unixepoch(produced) is null or produced>received then 1 end)
                    from packets where received>=?""",
                        (since,),
                    ).fetchone()
                )
                s["lastPacket"] = db.execute(
                    "select max(received) from packets"
                ).fetchone()[0]
                for key, ra, dec, observed, label, produced, received in db.execute(
                    """select k,ra,dec,observed,label,produced,received from packets order by rowid desc limit 32"""
                ):
                    add(
                        "ZTF" if name == "ztf" else "Rubin",
                        key,
                        ra,
                        dec,
                        status=label,
                        stamp=observed,
                        produced=produced,
                        received=received,
                    )
        except sqlite3.Error:
            errors.append(name)
    if store.path("analysis").exists():
        try:
            with closing(store.read(store.path("analysis"))) as db:
                for stamp, payload in db.execute(
                    "select stamp,doc from measured where mission='k2' order by rowid desc limit 25"
                ):
                    meta = json.loads(payload)
                    if "ra" in meta:
                        add(
                            "K2",
                            meta["name"],
                            meta["ra"],
                            meta["dec"],
                            stamp=stamp,
                            status="Campaign " + str(meta["campaign"]),
                            period=meta.get("period"),
                            snr=meta.get("later", {}).get("snr"),
                        )
        except sqlite3.Error:
            errors.append("analysis")
    storage = sum(f.stat().st_size for f in store.HOME.glob("*.sqlite"))
    return dict(
        points=list(points.values()),
        streams=streams,
        research=research_view.snapshot(now),
        k2=status("k2"),
        analysis=status("analysis"),
        storage=storage,
        capacity=store.CAP,
        kepler=status("kepler"),
        errors=errors,
        stamp=utc(now),
    )
