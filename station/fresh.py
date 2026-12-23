"""Read models for the fresh observations page. No alert enters discovery counts."""

import json
import time

import ephemeris_check
from common import DATA, fb, utc


def arrival_age(c, feed, now):
    """Receipt cohort, including backfills. Publication time is absent from these feeds."""
    seconds = sorted(
        age
        for (age,) in c.execute(
            """select unixepoch(received)-unixepoch(observed)
               from fresh_alerts where feed=? and received between ? and ?""",
            (feed, utc(now - 86400), utc(now)),
        )
        if age is not None and age >= 0
    )
    if not seconds:
        return dict(receipts=0)
    n = len(seconds)
    return dict(
        receipts=n,
        median=(seconds[(n - 1) // 2] + seconds[n // 2]) / 120,
        p90=seconds[(9 * n - 1) // 10] / 60,
        within15=sum(v <= 900 for v in seconds),
    )


def local_screen(now):
    try:
        status = json.loads((DATA / "asteroids/status.json").read_bytes())
        age = now - float(status["checked"])
        return dict(status, stale=not 0 <= age < 7200)
    except (KeyError, TypeError, ValueError, OSError):
        return {"stale": True, "promoted": False}


def recent(c):
    now = time.time()
    feeds = {}
    for item in c.execute("SELECT * FROM fresh_status"):
        entry = dict(item)
        entry["detail"] = json.loads(entry["detail"] or "{}")
        feeds[item["feed"]] = entry
    alerts = []
    for feed in ("ZTF", "Rubin"):
        summary = c.execute(
            """SELECT count(*) as total,max(observed) as observed,
           sum(observed>=?) as day,sum(companion is not null) as linked,
           sum(check_doc is not null) as checked_count,
           sum(json_array_length(check_doc,'$.matches')>0) as matches
           FROM fresh_alerts WHERE feed=?""",
            (utc(now - 86400), feed),
        ).fetchone()
        feeds.setdefault(feed, {}).update(summary)
        feeds[feed]["arrival"] = arrival_age(c, feed, now)
        for order in (
            "observed desc,score desc",
            "companion is not null desc, check_doc is not null desc,observed desc",
        ):
            for r in c.execute(
                f"""SELECT * FROM fresh_alerts WHERE feed=?
                ORDER BY {order} LIMIT 16""",
                (feed,),
            ):
                doc = dict(r)
                if doc["id"] in {a["id"] for a in alerts}:
                    continue
                doc["check_doc"] = json.loads(doc["check_doc"] or "null")
                doc["companion"] = json.loads(doc["companion"] or "null")
                doc["raw"] = json.loads(doc["raw"])
                alerts.append(doc)
    strip = c.execute("""select count(*) as total,max(observed) as observed,
        sum(targets>0) as usable,max(fetched) as last_download,max(modified) as modified,
        (select count(*) from photometry) as measured from strips""").fetchone()
    feeds.setdefault("TICA", {}).update(strip)
    tiles = []
    for r in c.execute("""SELECT s.sector,s.cam,s.ccd,max(s.observed) as observed,count(*) as fetched,
           count(p.digest) as measured,max(s.targets) as peaks,min(s.observed) as start,
           json_extract(ref.sky,'$[0][0]') as ra,json_extract(ref.sky,'$[0][1]') as dec
           FROM strips s LEFT JOIN photometry p USING(digest) LEFT JOIN tile_ref ref USING(sector,cam,ccd)
           WHERE s.sector=(select max(sector) from strips) GROUP BY s.sector,s.cam,s.ccd ORDER BY measured desc"""):
        item = dict(r)
        runs = c.execute(
            """select digest,stamp,frames,doc from tile_runs where sector=? and cam=? and ccd=?
        order by stamp desc limit 2""",
            tuple(r)[:3],
        ).fetchall()
        if runs:
            prev = runs[0]
            item["run"] = dict(
                digest=prev[0], stamp=prev[1], frames=prev[2], **json.loads(prev[3])
            )
            earlier = json.loads(runs[1][3])["leads"] if len(runs) > 1 else []
            last = {l["index"]: l["period"] for l in earlier}
            for lead in item["run"]["leads"]:
                lead["previous"] = last.get(lead["index"])
            if len(runs) > 1:
                item["run"]["prior"] = dict(
                    digest=runs[1][0], frames=runs[1][2], leads=len(earlier)
                )
        tiles.append(item)
    return dict(
        stamp=utc(),
        feeds=feeds,
        tiles=tiles,
        alerts=alerts,
        ephemerides=ephemeris_check.recent(c),
        minor=local_screen(now),
    )


def report(c, digest):
    if not c.execute("SELECT 1 FROM tile_runs WHERE digest=?", (digest,)).fetchone():
        raise KeyError("Missing TICA screen")
    doc = fb.read(DATA / "tiles" / (digest + ".json"))
    if fb.identity(doc) != digest:
        raise ValueError("Damaged TICA screen")
    return doc
