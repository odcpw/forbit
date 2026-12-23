"""Sample public, already filtered alert streams. A broker label is never a discovery."""

import fcntl
import hashlib
import json
import math
import re
import threading
import time
import traceback
from urllib.parse import urlencode

import ephemeris_check
import numpy as np
from archive_space import archive_has_room
from astropy.time import Time
from common import DATA, ROOT, connect, skybot_ok, utc
from scipy.spatial import cKDTree
from tica import request, setup, status

ZTF = "https://api.alerce.online/ztf/v1/objects/?"
RUBIN = "https://api.lsst.fink-portal.org/api/v1/tags?"
SKYBOT = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?"
COLUMNS = "diaSourceId ra dec midpointMjdTai reliability ssObjectId snr trailLength trail_flag isDipole isNegative timeWithdrawnMjdTai"
FEEDS = {"ZTF": 90, "Rubin": 90, "SkyBoT": 60, "Horizons": 300}


def init(c):
    setup(c)
    c.executescript("""
    CREATE TABLE IF NOT EXISTS fresh_alerts(
     feed TEXT,id TEXT,ra REAL,dec REAL,observed TEXT,received TEXT,
     score REAL,quality REAL,raw TEXT,url TEXT,digest TEXT,
     companion TEXT,check_doc TEXT,retry REAL DEFAULT 0,PRIMARY KEY(feed,id));
    CREATE INDEX IF NOT EXISTS alert_order ON fresh_alerts(feed,observed DESC);
    CREATE INDEX IF NOT EXISTS alert_pending ON fresh_alerts(observed DESC) WHERE check_doc IS NULL;
    """)
    ephemeris_check.init(c)


def query(feed, page=1):
    if feed == "ZTF":
        today = int(Time.now().utc.mjd)
        return ZTF + urlencode(
            {
                "classifier": "stamp_classifier",
                "class": "asteroid",
                "ndet": [1, 1],
                "firstmjd": [today - 1, today + 1],
                "order_by": "lastmjd",
                "order_mode": "DESC",
                "page_size": 250,
                "page": page,
            },
            doseq=True,
        )
    return RUBIN + urlencode(
        {
            "tag": "faint_trails",
            "n": 300,
            "columns": ",".join("r:" + k for k in COLUMNS.split()),
        }
    )


def unpack(feed, rows):
    if feed == "ZTF":
        rows = rows["items"]
    if not isinstance(rows, list):
        raise ValueError("Unexpected broker response")
    if not rows:
        return
    key = "lastmjd" if feed == "ZTF" else "r:midpointMjdTai"
    epochs = Time(
        [r[key] for r in rows], format="mjd", scale="utc" if feed == "ZTF" else "tai"
    ).utc.unix
    for r, t in zip(rows, epochs, strict=True):
        try:
            if not math.isfinite(t) or t < 1e9 or t > time.time() + 60:
                continue
            if feed == "ZTF":
                if r["class"] != "asteroid" or r["ndet"] != 1:
                    raise ValueError("ZTF filters not honored")
                ra, dec, id = r["meanra"], r["meandec"], r["oid"]
                quality = float(r["probability"])
                score = quality if quality >= 0.85 and not r.get("stellar") else 0
            else:
                ra, dec, id = r["r:ra"], r["r:dec"], str(r["r:diaSourceId"])
                quality = float(r.get("r:reliability") or 0)
                score = (
                    quality
                    if quality >= 0.8
                    and (r.get("r:snr") or 0) >= 7
                    and (r.get("r:trailLength") or 0) >= 2
                    and r.get("r:ssObjectId") in (0, None, "")
                    and not any(
                        r.get("r:" + k)
                        for k in [
                            "trail_flag",
                            "isDipole",
                            "isNegative",
                            "timeWithdrawnMjdTai",
                        ]
                    )
                    else 0
                )
            if not (
                0 <= ra < 360
                and -90 <= dec <= 90
                and 0 <= quality <= 1
                and re.fullmatch(r"[A-Za-z0-9]+", id)
            ):
                continue
            raw = json.dumps(r, sort_keys=True, allow_nan=False, separators=(",", ":"))
            yield (feed, id, ra, dec, utc(t), utc(), score, quality, raw)
        except (KeyError, TypeError, ValueError) as exc:
            if "not honored" in str(exc):
                raise
            continue


def link(c, feed, new):
    # Same-site, same-night straight line consistency. Require three distinct
    # times, wrap RA at zero and reject nearly stationary coincidences.
    if not new:
        return
    rows = c.execute(
        """select id,ra,dec,unixepoch(observed) from fresh_alerts
      where feed=? and score>0 and unixepoch(observed)>unixepoch()-7*86400
      order by observed desc limit 25000""",
        (feed,),
    ).fetchall()
    if len(rows) < 3:
        return
    ra, dec, ts = np.array([tuple(r)[1:] for r in rows]).T
    a, d = np.deg2rad([ra, dec])
    xyz = np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))
    tree = cKDTree(xyz)
    matches = []
    for i, r in enumerate(rows):
        if r[0] not in new:
            continue
        idx = np.array(tree.query_ball_point(xyz[i], np.deg2rad(0.55)))
        dt = (ts[idx] - ts[i]) / 3600
        use = (abs(dt) >= 0.12) & (abs(dt) < 4)
        idx, dt = idx[use], dt[use]
        if len(idx) < 2:
            continue
        xy = (
            np.column_stack(
                (
                    ((ra[idx] - ra[i] + 180) % 360 - 180) * np.cos(d[i]),
                    dec[idx] - dec[i],
                )
            )
            * 3600
        )
        vel = xy / dt[:, None]
        for j, v in enumerate(vel):
            if not 3 <= np.linalg.norm(v) <= 600:
                continue
            k = np.flatnonzero(
                (abs(dt - dt[j]) >= 0.12)
                & (np.linalg.norm(xy - dt[:, None] * v, axis=1) < 1.5)
            )
            if k.size:
                ids = sorted([r[0], rows[idx[j]][0], rows[idx[k[0]]][0]])
                matches.extend((json.dumps(ids), feed, x) for x in ids)
                break
    with c:
        c.executemany(
            "update fresh_alerts set companion=? where feed=? and id=? and companion is null",
            matches,
        )


def sample(c, feed, page=1):
    url = query(feed, page)
    payload, _ = request(url)
    rows = list(unpack(feed, json.loads(payload)))
    new = set()
    with c:
        for r in rows:
            digest = hashlib.sha256(r[-1].encode()).hexdigest()
            q = c.execute(
                """insert or ignore into fresh_alerts
            (feed,id,ra,dec,observed,received,score,quality,raw,url,digest) values(?,?,?,?,?,?,?,?,?,?,?)""",
                (*r, url, digest),
            )
            if q.rowcount and r[6]:
                new.add(r[1])
    link(c, feed, new)
    return dict(
        sample=len(rows),
        new_priority=len(new),
        url=url,
        oldest=min((r[4] for r in rows), default=None),
    )


def poll(c, feed):
    result = sample(c, feed)
    # Always check the head first. During quiet intervals look farther back
    # for earlier positions on the same night. Pages can overlap as data arrive.
    if feed == "ZTF" and result["sample"] == 250 and not result["new_priority"]:
        lane = "alerts-ztf-" + utc()[:10]
        row = c.execute("select pos from cursor where lane=?", (lane,)).fetchone()
        page = row[0] if row else 2
        if page <= 96:
            try:
                previous = sample(c, feed, page)
                result["backfill"] = previous
                done = previous["sample"] < 250 or previous["oldest"] < utc(
                    time.time() - 86400
                )
                with c:
                    c.execute(
                        "insert or replace into cursor values(?,?)",
                        (lane, 97 if done else page + 1),
                    )
            except (OSError, ValueError, KeyError) as e:
                # A failed historical page must not suppress the live poll.
                result["deferred"] = str(e)[:120]
                print("Earlier ZTF page deferred", page, e)
    return result


def check(c, *, small_bodies=False):
    # Avoid a flood of catalogue calls. Prefer corroborated motion and short
    # follow-up windows. Reserve a turn for each source when both have work.
    pref = "Rubin" if int(time.time() / 60) % 3 == 0 else "ZTF"
    r = c.execute(
        """select *,unixepoch(observed) as epoch from fresh_alerts
       where score>0 and check_doc is null and retry<=? and observed>?
       order by companion is not null desc,feed=? desc,
       (unixepoch(observed)+score*3600) desc limit 1""",
        (time.time(), utc(time.time() - 7 * 86400), pref),
    ).fetchone()
    if not r:
        return dict(phase="Waiting")
    code = "I41" if r["feed"] == "ZTF" else "X05"
    params = {
        "-ep": f"{r['epoch'] / 86400 + 2440587.5:.7f}",
        "-ra": r["ra"],
        "-dec": r["dec"],
        "-loc": code,
        "-rd": 0.04,
        "-mime": "text",
        "-output": "basic",
    }
    if small_bodies:
        params["-objFilter"] = "101"  # Asteroids and comets only
    url = SKYBOT + urlencode(params)
    with c:
        c.execute(
            "update fresh_alerts set retry=? where feed=? and id=?",
            (time.time() + 1800, r["feed"], r["id"]),
        )
    data, _ = request(url)
    lines = data.decode().splitlines()
    if not skybot_ok(data):
        if (
            not small_bodies
            and lines
            and lines[0].strip() == "# Flag: -1"
            and b"planetary_ephem: satellite: calceph_compute_unit error" in data
        ):
            return dict(phase="Satellite error", partial=True)
        raise ValueError("SkyBoT unavailable or unexpected response")
    matches = []
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        col = [x.strip() for x in line.split("|")]
        sigma, distance = float(col[6]), float(col[7])
        if not (
            math.isfinite(sigma)
            and math.isfinite(distance)
            and min(sigma, distance) >= 0
        ):
            raise ValueError("Invalid SkyBoT separation or error")
        if distance <= max(5, 3 * sigma):
            matches.append(dict(name=" ".join(col[:2]), arcsec=distance))
    if small_bodies and not matches:
        # Only save positive associations from a limited query. Leave the
        # full check pending, ineligible for empty-field/Horizons handling.
        return dict(phase="Limited search pending", partial=True)
    doc = dict(
        url=url,
        checked=utc(),
        partial=small_bodies,
        matches=matches,
        sha256=hashlib.sha256(data).hexdigest(),
        response=data.decode(),
    )
    with c:
        c.execute(
            "update fresh_alerts set check_doc=? where feed=? and id=?",
            (json.dumps(doc), r["feed"], r["id"]),
        )
    return dict(
        phase="Checking", id=r["id"], matches=len(matches), partial=small_bodies
    )


def loop(feed):
    c = connect()
    delay = FEEDS[feed]
    limited_until = 0.0
    while True:
        try:
            if not archive_has_room(ROOT):
                raise OSError("Disk reserve")
            if feed == "Horizons":
                result = ephemeris_check.live(c)
            elif feed == "SkyBoT":
                result = check(c, small_bodies=time.monotonic() < limited_until)
                if result["phase"] == "Satellite error":
                    # Keep the same one-request-per-turn budget. Probe all
                    # classes again in 15 minutes, sooner after a restart.
                    limited_until = time.monotonic() + 900
            else:
                result = poll(c, feed)
            if feed == "SkyBoT" and (
                result.get("partial") or time.monotonic() < limited_until
            ):
                status(
                    c,
                    feed,
                    result,
                    error="Satellite calculation failed. Asteroid and comet matches only.",
                )
            else:
                status(c, feed, result)
            delay = FEEDS[feed]
        except Exception as e:
            traceback.print_exc()
            status(c, feed, error=e)
            delay = min(delay * 2, 1200)
        time.sleep(delay)


def main():
    lock = (DATA / "alerts.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    c = connect()
    init(c)
    workers = [
        threading.Thread(target=loop, args=(feed,), daemon=True) for feed in FEEDS
    ]
    for worker in workers:
        worker.start()
    while all(w.is_alive() for w in workers):
        # Keep checked evidence and possible linkages. Expire only transient
        # unreviewed broker rows after a month.
        with c:
            c.execute(
                "delete from fresh_alerts where received<? and check_doc is null and companion is null",
                (utc(time.time() - 30 * 86400),),
            )
        time.sleep(3600)


if __name__ == "__main__":
    main()
