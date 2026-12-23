"""Bulk, site-specific MPC screen. This sidecar never decides novelty or eligibility."""

from contextlib import closing
from email.utils import parsedate_to_datetime
from pathlib import Path
from urllib.request import Request, urlopen
import argparse
import fcntl
import json
import os
import sqlite3
import time
import numpy as np
from astropy.time import Time
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree
import minor as m
from ephemeris_check import digest
from archive_space import archive_has_room
from minor import DIR, S, AS, ensure

URL = "https://www.minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz"
DB = DIR / "matches.sqlite"
CAT = DIR / "MPCORB.DAT.gz"
LIB = DIR / "perturb.so"


def refresh():
    if CAT.exists() and time.time() - CAT.stat().st_mtime < 3 * 86400:
        return
    dest = DIR / "incoming.gz"
    with (
        urlopen(
            Request(URL, headers={"User-Agent": "fOrbit/0.1 public orbit cache"}),
            timeout=60,
        ) as r,
        dest.open("wb") as f,
    ):
        stamp = parsedate_to_datetime(r.headers["Last-Modified"]).timestamp()
        ensure(-120 <= time.time() - stamp <= 7 * 86400, "catalogue date")
        while block := r.read(1048576):
            ensure(f.tell() + len(block) <= 140000000, "oversized catalogue")
            f.write(block)
        f.flush()
        os.fsync(f.fileno())
    m.elements(dest)
    os.utime(dest, (stamp, stamp))
    os.replace(dest, CAT)


def direction(state, obs, center):
    # At most half an hour from the integration epoch before light time.
    x = state[:, :3]
    v = state[:, 3:]
    a = -m.MU * x / (np.linalg.norm(x, axis=1) ** 3)[:, None]
    v0 = x - obs[..., :3]
    y = v0
    for _ in range(3):
        dt = (obs[..., 3] - center - np.linalg.norm(y, axis=1) / 173.144632674)[:, None]
        y = v0 + dt * (v + 0.5 * dt * a)
    return y / np.linalg.norm(y, axis=1)[:, None]


def cones(state, ids, center, obs, targets, mid):
    tree = cKDTree(direction(state, mid, center))
    # 480 arcsec includes half an hour at the linker's 600 arcsec/hour.
    for start in range(0, len(obs), 1024):
        end = min(start + 1024, len(obs))
        lists = tree.query_ball_point(targets[start:end], 480 / AS)
        lengths = np.array([len(q) for q in lists])
        a = np.repeat(np.arange(start, end), lengths)
        b = np.fromiter((k for q in lists for k in q), dtype=np.int64)
        pred = direction(state[b], obs[a], center)
        dist = (
            2
            * AS
            * np.arcsin(np.minimum(1, np.linalg.norm(targets[a] - pred, axis=1) / 2))
        )
        for k, d in zip(lists, np.split(dist, np.cumsum(lengths)[:-1]), strict=True):
            j = np.argsort(d)
            if len(j) and d[j[0]] <= 30:
                yield (
                    ids[k[j[0]]].decode(),
                    round(float(d[j[0]]), 4),
                    int((d <= 30).sum()),
                )
            else:
                yield None, None, 0


def observations(feed, rows):
    jd = []
    ra = []
    dec = []
    for row in rows:
        raw = row["raw"]
        ensure(digest(raw.encode()) == row["digest"], "alert hash")
        doc = json.loads(raw)
        if feed == "ZTF":
            k, a, d, t = (
                doc["oid"],
                doc["meanra"],
                doc["meandec"],
                float(doc["lastmjd"]) + 2400000.5,
            )
        else:
            k, a, d, t = (
                str(doc["r:diaSourceId"]),
                doc["r:ra"],
                doc["r:dec"],
                Time(doc["r:midpointMjdTai"], format="mjd", scale="tai").utc.jd,
            )
        ensure(
            k == row["id"]
            and a == row["ra"]
            and d == row["dec"]
            and abs((t - 2440587.5) * 86400 - row["stamp"]) < 1.01,
            "mismatched sample",
        )
        jd.append(t)
        ra.append(a)
        dec.append(d)
    a, d = np.radians([ra, dec])
    vec = np.c_[np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)]
    grid = np.linspace(min(jd) - 1 / 24, max(jd) + 1 / 24, 65)
    return CubicSpline(grid, m.observer(feed, grid))(jd), vec


def initialize(c):
    c.executescript("""pragma page_size=4096; pragma max_page_count=65536;
    create table if not exists hits(feed text,id text,digest text,observed real,designation text,arcsec real,near int,version text,primary key(feed,id)) without rowid;
    create table if not exists meta(version text primary key,doc text);
    create table if not exists audits(g text primary key,doc text);""")


def run():
    started = time.time()
    ensure(0 <= started - CAT.stat().st_mtime < 7 * 86400, "stale orbit file")
    ids, state, center, source, total, counts = m.prepare(
        CAT, LIB, int(Time.now().tdb.jd) - 3
    )
    version = digest(
        (source + m.sha(Path(__file__)) + m.sha(Path(m.__file__)) + m.sha(LIB)).encode()
    )
    meta = dict(
        source=source,
        version=version,
        used=len(ids),
        total=total,
        epoch=center,
        orbit_bins=counts.tolist(),
        catalogue=CAT.stat().st_mtime,
    )
    with closing(sqlite3.connect(DB.as_uri(), uri=True, timeout=10)) as c:
        initialize(c)
        with c:
            c.execute("delete from hits where observed<unixepoch()-9*86400")
            c.execute(
                "insert or ignore into meta values(?,?)", (version, json.dumps(meta))
            )
        c.row_factory = sqlite3.Row
        c.execute(
            "attach database ? as survey", ((S / "index.db").as_uri() + "?mode=ro",)
        )
        since = int(started) - 7 * 86400
        groups = c.execute(
            """select a.feed,cast(unixepoch(a.observed)/3600 as int) as hr,count(*) n
           from survey.fresh_alerts a left join hits b on a.feed=b.feed and a.id=b.id and a.digest=b.digest and b.version=?
           where a.score>0 and unixepoch(a.observed)>=? and b.id is null group by 1,2 order by 2 desc""",
            (version, since),
        ).fetchall()
        epoch = center
        count = 0
        complete = True
        for feed, hr, n in groups:
            if not archive_has_room(m.HOME):
                complete = False
                break
            rows = c.execute(
                """select a.*,unixepoch(a.observed) as stamp from survey.fresh_alerts a left join hits b
                on a.feed=b.feed and a.id=b.id and a.digest=b.digest and b.version=?
                where a.feed=? and a.score>0 and a.observed>=strftime('%Y-%m-%dT%H:%M:%S',?,'unixepoch')
                and a.observed<strftime('%Y-%m-%dT%H:%M:%S',?,'unixepoch') and b.id is null order by a.observed""",
                (version, feed, max(hr * 3600, since), (hr + 1) * 3600),
            ).fetchall()
            if not rows:
                continue
            obs, vec = observations(feed, rows)
            target = float(Time(hr * 3600 + 1800, format="unix").tdb.jd)
            m.advance(state, epoch, target, LIB, counts, 1.0)
            epoch = target
            found = list(
                cones(
                    state,
                    ids,
                    epoch,
                    obs,
                    vec,
                    m.observer(feed, [(hr * 3600 + 1800) / 86400 + 2440587.5])[0],
                )
            )
            with c:
                c.executemany(
                    "insert or replace into hits values(?,?,?,?,?,?,?,?)",
                    [
                        (feed, r["id"], r["digest"], r["stamp"], *h, version)
                        for r, h in zip(rows, found, strict=True)
                    ],
                )
            count += len(rows)
            print(feed, hr, count, round(time.time() - started, 2), flush=True)
        summary = dict(
            meta,
            processed=count,
            complete=complete,
            seconds=round(time.time() - started, 2),
            counts=[
                list(r)
                for r in c.execute(
                    """select feed,count(*),sum(near=1),sum(near>1),sum(near=0)
            from hits where version=? and observed>=? group by feed""",
                    (version, since),
                )
            ],
            checked=time.time(),
            labels=["feed", "alerts", "one_within_30as", "multiple", "unresolved"],
            promoted=False,
        )
        tmp = DIR / "status.tmp"
        tmp.write_text(json.dumps(summary, allow_nan=False))
        os.replace(tmp, DIR / "status.json")
        print(summary, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--refresh", action="store_true")
    args = p.parse_args()
    DIR.mkdir(exist_ok=True)
    with (DIR / "run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        ensure(archive_has_room(m.HOME, bulk=True), "storage reserve")
        if args.refresh:
            refresh()
        run()
