"""Read models for the stellar archive. Dates are approximate geocentric UTC predictions."""

from common import *
from programs import WEIGHTS, watch
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy.constants import c as light
import astropy.units as u
from datetime import datetime, timezone
import re
from functools import lru_cache


def find(c, k):
    if not re.fullmatch("[0-9]{1,9}", k):
        raise ValueError("bad star")
    row = c.execute("select * from stars where kic=?", (k,)).fetchone()
    if not row:
        raise ValueError("unknown target")
    out = dict(row)
    out["planets"] = json.loads(row["planets"])
    return out


def visits(c, k):
    r = c.execute("select * from visits where kic=?", (k,)).fetchone()
    if not r:
        return None
    record = fb.read(DATA / "watch" / (r["digest"] + ".json"))
    return dict(digest=r["digest"], **record)


def focus(c, k):
    row = find(c, k)
    with c:
        watch(c, k, "Focused by observer", 90)
        # Do not change programme fractions or interrupt a running observation.
        c.execute(
            "update jobs set rank=max(rank,10000) where lane='kepler' and key=? and finished is null",
            (row["kic"],),
        )
    return {"focused": k}


@lru_cache(maxsize=512)
def predictions(ra, dec, key, day):
    entries = json.loads(key)
    start = Time(day, scale="utc").tdb.jd - 2454833
    windows = []
    for p in entries:
        if not p.get("period") or p["period"] < 0.01:
            continue
        epoch = p["epoch"]
        i = int(np.ceil((start - epoch) / p["period"]))
        for j in range(i, i + 50):
            center = epoch + j * p["period"]
            if center > start + 60:
                break
            windows.append((center, p))
    if not windows:
        return []
    windows.sort(key=lambda v: v[0])
    t = Time([x[0] + 2454833 for x in windows], format="jd", scale="tdb")
    lon, lat = np.deg2rad([ra, dec])
    unit = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    delay = unit @ get_body_barycentric("earth", t).xyz.to_value(u.m) / light.value
    actual = (t - delay * u.s).utc
    return [
        dict(
            time=stamp[:16] + "Z",
            period=p["period"],
            name=p["name"],
            hours=p["hours"],
            source=p.get("status", "Provisional"),
            bkjd=round(v, 7),
        )
        for (v, p), stamp in zip(windows, actual.isot)
    ]


def star(c, k):
    s = find(c, k)
    row = c.execute("select * from watchlist where kic=?", (k,)).fetchone()
    s["watch"] = dict(row) if row else None
    if s["watch"] and row["error"]:
        s["watch"]["error"] = "Archive check deferred"
    r = c.execute(
        "select id,status,period,score,review,stamp from records where name=? order by stamp desc limit 1",
        ("KIC " + k,),
    ).fetchone()
    s["run"] = dict(r) if r else None
    screen = c.execute("select id,doc from screens where kic=?", (k,)).fetchone()
    if screen:
        rec = json.loads(screen["doc"])
        if fb.identity(rec) != screen["id"]:
            raise ValueError("bad screen")
        result = rec["result"]
        s["first"] = {
            x: result.get(x)
            for x in (
                "period",
                "flags",
                "path",
                "holdout",
                "removed",
                "program",
                "extended",
                "early_plot",
                "late_plot",
                "points",
                "trials",
                "status",
                "hours",
            )
        }
    doc = visits(c, k)
    prof = c.execute("select payload from profiles where kic=?", (k,)).fetchone()
    profile = json.loads(prof[0]) if prof else {}
    entries = list(s["planets"])
    if doc:
        result = doc["result"]
        s["visit"] = dict(
            digest=doc["digest"],
            stamp=doc["created"],
            sectors=doc["available"],
            neighbors=doc["info"]["neighbors"],
            result=result,
        )
        if "profile" in result and not profile:
            profile = result["profile"]
        if (
            result.get("fit")
            and (doc["info"].get("run") or profile.get("extended"))
            and not any(
                abs(p["period"] / result["fit"]["period"] - 1) < 0.002 for p in entries
            )
        ):
            entries.insert(0, result["fit"])
    path = DATA / "references" / (k + ".json")
    if path.exists():
        digest = json.loads(path.read_text())["digest"]
        if not re.fullmatch("[0-9a-f]{64}", digest):
            raise ValueError("Invalid reference")
        doc = fb.read(path.parent / (digest + ".json"))
        if doc["info"]["kic"] != k:
            raise ValueError("Wrong reference")
        s["reference"] = dict(digest=digest, **doc)
    if profile.get("flag") and profile.get("review_pairs"):
        pair = profile["review_pairs"][0]
        for p in pair["periods"][:4]:
            entries.append(
                dict(
                    name="Two-event alias",
                    status="Unverified alias",
                    period=p,
                    epoch=pair["first"],
                    hours=next(
                        e["hours"]
                        for e in profile["events"]
                        if e["day"] == pair["first"]
                    ),
                )
            )
    s["profile"] = profile
    s["calendar"] = predictions(s["ra"], s["dec"], json.dumps(entries), utc()[:10])
    s["calibration"] = [
        json.loads(r[0])
        for r in c.execute("select doc from controls where kic=?", (k,))
    ]
    return s


def stars(c, q):
    program = q.get("group", "watch")
    offset = max(0, int(q.get("offset", 0)))
    term = q.get("q", "").strip().lower().replace("kic", "").strip()[:45]
    params = []
    clause = "1"
    order = "s.priority DESC"
    if term:
        if term.isdigit():
            clause = "s.kic GLOB ?"
            params = [term + "*"]
            order = "length(s.kic), s.kic"
        else:
            clause = "s.planets LIKE ?"
            params = ['%"name": "%' + term + "%"]
    elif program == "watch":
        clause = "w.kic is not null"
        order = "w.urgent DESC,w.last is not null DESC,s.priority DESC"
    elif program == "processed":
        clause = "p.kic is not null"
        order = "p.stamp DESC"
    elif program == "multi":
        clause = "s.confirmed>=2"
    elif program in ("outside", "gap", "outside2", "gap2", "comparison"):
        clause = "s.kic in (select kic from coverage where bucket=?)"
        params = [program]
    elif program in WEIGHTS:
        clause = "s.program=?"
        params = [program]
    elif program == "rare":
        clause = "p.rarities>0"
        order = "json_extract(p.payload,'$.flag') is not null DESC, p.stamp DESC"
    elif program == "review":
        clause = "w.urgent>=40"
        order = "w.urgent desc,w.added desc"
    rows = c.execute(
        """select s.kic,s.program,s.confirmed,s.mag,s.quarters,w.reason,p.rarities,
      v.sectors,p.stamp from stars s left join profiles p on p.kic=s.kic left join watchlist w on s.kic=w.kic
      left join visits v on v.kic=s.kic where """
        + clause
        + " ORDER BY "
        + order
        + " LIMIT 21 OFFSET ?",
        (*params, offset),
    ).fetchall()
    return dict(rows=[dict(x) for x in rows[:20]], more=len(rows) > 20)


def overview(c):
    programs = {}
    for r in c.execute("select program,count(*) n from stars group by program"):
        programs[r[0]] = dict(size=r[1], weight=WEIGHTS[r[0]], done=0)
    for r in c.execute("select program,count(*) from program_runs group by program"):
        programs[r[0]]["done"] = r[1]
    total, done = c.execute("select count(*),count(last) from watchlist").fetchone()
    programs["watch"] = dict(size=total, done=done, weight=None)
    # Count tries separately from unique IDs. Show actual elapsed scan time, not GPU utilization.
    start = c.execute("select min(stamp) from program_runs").fetchone()[0]
    perf = {}
    if start:
        science = c.execute("select sum(seconds) from program_runs").fetchone()[0]
        control = c.execute(
            "select coalesce(sum(seconds),0) from controls where stamp>=?", (start,)
        ).fetchone()[0]
        at = utc(time.time() - 3600)
        completed, periods, fetch = c.execute(
            "select count(*),coalesce(sum(trials),0),avg(fetch) from screens where trials>0 and stamp>=?",
            (at,),
        ).fetchone()
        perf = dict(
            since=start,
            calibration=round(100 * control / max(1, science + control), 1),
            periods=periods,
            completed=completed,
            fetch=round(fetch or 0, 1),
        )
    # Independent evidence first. S/N breaks ties among comparable classes only.
    board = []
    reports = json.loads((HERE / "reports.json").read_text())
    for row in c.execute("""select r.id,r.name,coalesce(t.period,r.period) period,coalesce(t.score,r.score) score,r.review,v.snr,v.sectors,t.id is not null gpu
        from records r left join visits v on v.kic=substr(r.name,5)
        left join alternates t on t.id=r.id where r.source='kepler' and (r.review=1 or t.id is not null)
        order by (coalesce(v.snr,0)>=5) desc,r.review desc,score desc limit 30"""):
        board.append(
            dict(
                kic=row["name"].split()[1],
                category="Public report"
                if any(
                    v["kic"] == row["name"].split()[1]
                    and (v["period"] is None or abs(row["period"] / v["period"] - 1) < 0.002)
                    for v in reports
                )
                else ("GPU signal" if row["gpu"] else "Periodic"),
                **dict(row),
            )
        )
    for row in c.execute("""select p.kic,p.payload,v.snr from profiles p left join visits v using(kic)
        where json_extract(p.payload,'$.extended') is not null order by p.stamp desc limit 15"""):
        ext = json.loads(row["payload"])["extended"]
        board.append(
            dict(
                kic=row["kic"],
                category="Extended period",
                period=ext["period"],
                score=ext["holdout"]["snr"],
                snr=row["snr"],
            )
        )
    for row in c.execute("""select kic,payload from profiles where rarities>0 and json_extract(payload,'$.flag') is not null
       order by (json_extract(payload,'$.flag')='Possible pair') DESC, (select max(json_extract(value,'$.snr')) from json_each(payload,'$.events')) desc limit 15"""):
        s = json.loads(row["payload"])
        board.append(
            dict(
                kic=row["kic"],
                category=s["flag"],
                score=max(
                    x["snr"]
                    for x in s["events"]
                    if x["day"] not in s.get("shared_epochs", [])
                    and x["aperture"]
                    and x["depth"] < 30000
                ),
            )
        )
    return dict(
        programs=programs,
        performance=perf,
        multi=c.execute("select count(*) from stars where confirmed>=2").fetchone()[0],
        news=[
            dict(r)
            for r in c.execute("select * from news order by stamp desc limit 40")
        ],
        board=board,
        launches=c.execute("select count(*) from program_runs").fetchone()[0],
        planned=c.execute(
            "select count(*) from watchlist where urgent>=10 and next<?", (time.time(),)
        ).fetchone()[0],
    )
