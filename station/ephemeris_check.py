"""Compare linked alerts with topocentric JPL positions. Diagnostic only."""

import argparse
import csv
import fcntl
import hashlib
import itertools
import json
import math
import re
import sqlite3
import time
from datetime import UTC, datetime
from http.client import HTTPException
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from astropy.time import Time

SITES = {
    "ZTF": ("I41", "Palomar Mountain--ZTF"),
    "Rubin": ("X05", "Simonyi Survey Telescope, Rubin Obs."),
}
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api?format=json&"
# Every exposure must agree. This is a diagnostic tolerance, not a veto.
TOLERANCE = 1.0
EMPTY = """companion IS NOT NULL AND check_doc IS NOT NULL
           AND json_array_length(check_doc,'$.matches')=0"""


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def init(c):
    c.executescript(f"""
        CREATE TABLE IF NOT EXISTS fresh_ephemeris(
          feed TEXT,companion TEXT,checked TEXT,attempts INTEGER,
          retry REAL,doc TEXT,PRIMARY KEY(feed,companion));
        CREATE INDEX IF NOT EXISTS alert_empty_link
          ON fresh_alerts(feed,companion) WHERE {EMPTY};
    """)


def prepare(rows):
    """Use original broker coordinates and timestamps, including Rubin TAI."""
    require(len(rows) == 3 and len({r["id"] for r in rows}) == 3, "Invalid group")
    feed = rows[0]["feed"]
    common = None
    samples = []
    for r in rows:
        require(
            r["feed"] == feed and digest(r["raw"].encode()) == r["digest"],
            "Broker receipt changed",
        )
        a = json.loads(r["raw"])
        if feed == "ZTF":
            key, ra, dec = a["oid"], a["meanra"], a["meandec"]
            jd = float(a["lastmjd"]) + 2400000.5
        else:
            key, ra, dec = str(a["r:diaSourceId"]), a["r:ra"], a["r:dec"]
            jd = float(Time(a["r:midpointMjdTai"], format="mjd", scale="tai").utc.jd)
        require(
            key == r["id"]
            and ra == r["ra"]
            and dec == r["dec"]
            and 0 <= ra < 360
            and -90 <= dec <= 90
            and abs(
                (jd - 2440587.5) * 86400
                - datetime.fromisoformat(r["observed"]).timestamp()
            )
            < 1.01,
            "Broker position or epoch changed",
        )
        sky = json.loads(r["check_doc"])
        require(
            sky["matches"] == [] and digest(sky["response"].encode()) == sky["sha256"],
            "SkyBoT receipt changed",
        )
        # Use every numbered asteroid in the cone, including those outside the
        # proximity gate. Only the intersection nominates a JPL lookup.
        numbers = set()
        for line in sky["response"].splitlines():
            number = line.partition("|")[0].strip()
            if re.fullmatch("[1-9][0-9]{0,8}", number):
                numbers.add(number)
        common = numbers if common is None else common & numbers
        samples.append(
            {
                "id": key,
                "ra": ra,
                "dec": dec,
                "jd": jd,
                "broker_sha256": r["digest"],
                "skybot_sha256": sky["sha256"],
            }
        )
    samples.sort(key=lambda x: x["jd"])
    require(
        all(b["jd"] > a["jd"] for a, b in itertools.pairwise(samples)), "Repeated epoch"
    )
    return {"site": SITES[feed][0], "samples": samples, "numbers": sorted(common)}


def fetch(url):
    with urlopen(
        Request(url, headers={"User-Agent": "fOrbit asteroid cross-check"}), timeout=30
    ) as response:
        data = response.read(262145)
    require(len(data) <= 262144, "Oversized response")
    return data


def exposure_times(plan):
    """Use Fink's public ZTF metadata only for exactly identified exposures."""
    ids = [s["id"] for s in plan["samples"]]
    require(
        all(re.fullmatch(r"ZTF[0-9]{2}[a-z]{7}", key) for key in ids),
        "Unexpected ZTF key",
    )
    url = "https://api.ztf.fink-portal.org/api/v1/objects?" + urlencode(
        {
            "objectId": ",".join(ids),
            "columns": "i:objectId,i:jd,i:exptime,i:ra,i:dec,i:ssnamenr",
            "output-format": "json",
        }
    )
    data = fetch(url)
    matches = {}
    for row in json.loads(data):
        key = row["i:objectId"]
        for s in plan["samples"]:
            if (
                s["id"] == key
                and abs(float(row["i:jd"]) - s["jd"]) < 1e-7
                and abs(float(row["i:ra"]) - s["ra"]) < 1e-7
                and abs(float(row["i:dec"]) - s["dec"]) < 1e-7
            ):
                seconds = float(row["i:exptime"])
                require(0 < seconds <= 600, "Unexpected exposure time")
                matches.setdefault(key, []).append(
                    (seconds, str(row.get("i:ssnamenr") or "")[:30])
                )
    for s in plan["samples"]:
        match = matches.get(s["id"], [])
        if len(match) == 1:
            s["exposure_s"], s["survey_tag"] = match[0]
    plan["fink_sha256"] = digest(data)


def epochs(plan):
    # Broker timestamps always define the primary comparison. Additional
    # midpoint estimates are diagnostics and can never change that outcome.
    for i, s in enumerate(plan["samples"]):
        yield s["jd"], i, "raw"
        if "exposure_s" in s:
            yield s["jd"] + s["exposure_s"] / 172800, i, "midpoint"


def url_for(plan):
    (number,) = plan["numbers"]
    params = {
        "COMMAND": number + ";",
        "CENTER": plan["site"] + "@399",
        "QUANTITIES": "1",
        "OBJ_DATA": "NO",
        "EPHEM_TYPE": "OBSERVER",
        "TIME_TYPE": "UT",
        "ANG_FORMAT": "DEG",
        "CSV_FORMAT": "YES",
        "EXTRA_PREC": "YES",
        "CAL_FORMAT": "JD",
        "TLIST_TYPE": "JD",
        "TLIST": ",".join(f"{jd:.9f}" for jd, _, _ in sorted(epochs(plan))),
    }
    return HORIZONS + urlencode({k: "'" + v + "'" for k, v in params.items()})


def separation(ra, dec, x, y):
    """Angular separation in arcseconds, with RA wrap and polar geometry."""
    a, b = math.radians(dec), math.radians(y)
    h = (
        math.sin((b - a) / 2) ** 2
        + math.cos(a) * math.cos(b) * math.sin(math.radians(x - ra) / 2) ** 2
    )
    return math.degrees(2 * math.asin(math.sqrt(min(h, 1)))) * 3600


def evaluate(plan, data):
    doc = json.loads(data)
    require(
        "error" not in doc and doc["signature"]["source"] == "NASA/JPL Horizons API",
        "JPL lookup unavailable",
    )
    require(isinstance(doc["result"], str), "Expected a JPL observation table")
    header, lines = doc["result"].split("$$SOE")
    rows, _ = lines.split("$$EOE")
    (number,) = plan["numbers"]
    site = dict(SITES.values())[plan["site"]]
    require(
        re.search(r"^Target body name: +" + number + r"\b", header, re.MULTILINE)
        and f"Center-site name: {site}" in header.splitlines()
        and re.search(r"^Center body name: +Earth \(399\)", header, re.MULTILINE),
        "Wrong target or observing site",
    )
    require(
        re.search(r"^RA format +: DEG *$", header, re.MULTILINE)
        and re.search(
            r"^Date_+JDUT, , , R\.A\._+\(ICRF\), DEC_+\(ICRF\), *$",
            header,
            re.MULTILINE,
        ),
        "Unexpected time, frame or units",
    )
    predictions = [{} for _ in plan["samples"]]
    for row, (epoch, i, mode) in zip(
        csv.reader(rows.strip().splitlines()), sorted(epochs(plan)), strict=True
    ):
        s = plan["samples"][i]
        jd, _, _, x, y, _ = row
        ra, dec = float(x), float(y)
        require(
            abs(float(jd) - epoch) < 1e-8 and 0 <= ra < 360 and -90 <= dec <= 90,
            "Wrong prediction epoch or invalid position",
        )
        answer = {
            "jd": epoch,
            "ra": ra,
            "dec": dec,
            "arcsec": separation(s["ra"], s["dec"], ra, dec),
        }
        if mode == "raw":
            predictions[i].update(answer)
        else:
            predictions[i]["midpoint"] = answer
    maximum = max(p["arcsec"] for p in predictions)
    return dict(
        **plan,
        state="consistent" if maximum <= TOLERANCE else "unresolved",
        max_arcsec=maximum,
        number=number,
        predictions=predictions,
        jpl_url=url_for(plan),
        jpl_sha256=digest(data),
        api=doc["signature"]["version"],
    )


def lookup(plan):
    if len(plan["numbers"]) != 1:
        return dict(
            **plan,
            state="unresolved",
            reason="Need exactly one common numbered asteroid",
        )
    # Serial across the service and a command-line replay from this checkout.
    with Path(__file__).open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if plan["site"] == "I41":
            try:
                exposure_times(plan)
            except (ValueError, KeyError, TypeError, OSError, HTTPException) as exc:
                plan["metadata_error"] = str(exc)[:140]
        data = fetch(url_for(plan))
    return evaluate(plan, data)


def pending(c, recorded):
    # Group labels can overlap. A member may point to an earlier triplet.
    # Recheck eligibility of every actual member before looking anything up.
    clause = ""
    if recorded:
        clause = """AND NOT EXISTS(SELECT 1 FROM fresh_ephemeris AS e
             WHERE e.feed=a.feed AND e.companion=a.companion AND
             (e.retry IS NULL OR e.retry>unixepoch()))"""
    groups = c.execute(f"""SELECT feed,companion FROM fresh_alerts AS a
        WHERE {EMPTY} {clause} GROUP BY feed,companion
        ORDER BY max(observed) DESC,feed,companion""").fetchall()
    for feed, group in groups:
        ids = json.loads(group)
        if feed not in SITES or len(ids) != 3 or len(set(ids)) != 3:
            continue
        rows = c.execute(
            """SELECT * FROM fresh_alerts WHERE feed=? AND id in (?,?,?)
           AND check_doc IS NOT NULL AND json_array_length(check_doc,'$.matches')=0""",
            (feed, *ids),
        ).fetchall()
        if len(rows) == 3:
            yield feed, group, rows


def check(c, *, record=True, request=True):
    """One bounded live request, or one read-only retrospective result per yield."""
    for feed, group, rows in pending(c, record):
        try:
            plan = prepare(rows)
            doc = lookup(plan) if request else dict(**plan, state="preview")
        except (ValueError, KeyError, TypeError, OSError, HTTPException) as exc:
            doc = {"state": "error", "reason": str(exc)[:180]}
        if record:
            require(request, "Cannot store a preview")
            retry = time.time() + 3600 if doc["state"] == "error" else None
            with c:
                c.execute(
                    """INSERT INTO fresh_ephemeris VALUES(?,?,?,1,?,?)
                    ON CONFLICT(feed,companion) DO UPDATE SET
                    checked=excluded.checked,attempts=attempts+1,
                    retry=CASE WHEN attempts<2 THEN excluded.retry END,doc=excluded.doc
                    WHERE fresh_ephemeris.retry<=unixepoch()""",
                    (
                        feed,
                        group,
                        datetime.now(UTC).isoformat(timespec="seconds"),
                        retry,
                        json.dumps(doc, allow_nan=False, separators=(",", ":")),
                    ),
                )
        yield dict(feed=feed, ids=json.loads(group), **doc)


def live(c):
    result = next(check(c), None)
    if not result:
        return {"phase": "Waiting"}
    if result["state"] == "error":
        raise ValueError(result["reason"])
    return {"phase": result["state"], "feed": result["feed"], "ids": result["ids"]}


def recent(c):
    if not c.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name='fresh_ephemeris'"
    ).fetchone():
        return []
    return [
        dict(feed=feed, ids=json.loads(group), checked=stamp, **json.loads(raw))
        for feed, group, stamp, raw in c.execute(
            "SELECT feed,companion,checked,doc FROM fresh_ephemeris ORDER BY checked DESC LIMIT 16"
        )
    ]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("db", type=Path)
    p.add_argument(
        "--limit", type=int, choices=range(1, 25), default=12, metavar="1..24"
    )
    p.add_argument(
        "--request",
        action="store_true",
        help="Request JPL ephemerides without storing responses",
    )
    p.add_argument(
        "--record",
        action="store_true",
        help="Store diagnostics for pending triplets only",
    )
    args = p.parse_args()
    if args.record and not args.request:
        p.error("--record requires --request")
    db = args.db.resolve(strict=True)
    c = sqlite3.connect(
        db.as_uri() + ("?mode=rw" if args.record else "?mode=ro"), uri=True, timeout=8
    )
    c.row_factory = sqlite3.Row
    c.execute("PRAGMA temp_store=MEMORY")
    if args.record:
        from archive_space import archive_has_room
        from common import DB, ROOT

        require(
            db == DB.resolve() and archive_has_room(ROOT),
            "Check station database or budget",
        )
        init(c)
    else:
        c.execute("PRAGMA query_only=ON")
    try:
        stream = check(c, record=args.record, request=args.request)
        for i in range(args.limit):
            if args.record and not archive_has_room(ROOT):
                raise OSError("Storage pause")
            if i and args.request:
                time.sleep(2)
            row = next(stream, None)
            if row is None:
                break
            print(json.dumps(row, allow_nan=False, sort_keys=True), flush=True)
    finally:
        c.close()


if __name__ == "__main__":
    main()
