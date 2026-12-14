"""Newest TICA sectors. Keep compact measurements and a bounded pixel cache."""

import fcntl
import hashlib
import io
import json
import os
import re
import shutil
import time
import traceback
from concurrent.futures import ThreadPoolExecutor
from email.utils import parsedate_to_datetime
from urllib.request import Request, urlopen

import numpy as np
from astropy.io import fits
from astropy.time import Time
from common import DATA, ROOT, connect, utc
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree

BASE = "https://archive.stsci.edu/hlsps/tica/"
CACHE = DATA / "tica"
# First 80 science rows, including room for the FITS header. Never store a
# partial FITS as a complete exposure in the permanent telescope archive.
SIZE = 80 * 2136 * 4 + 28800
LIMIT = 1550000000
DAILY = 3 * 2**30
# Try deeper cadence coverage with unchanged slots and pixel cache. Leave
# unused credits on the table whenever the archive or photometry falls behind.
EXPANDED = 5 * 2**30
POLL = 1800
RECENT = 432  # 24 hours at 200 seconds per exposure
RESERVE = 16 * (RECENT // 6 + 1)
DETECTORS = [(cam, ccd) for ccd in (2, 3, 1, 4) for cam in range(1, 5)]


def setup(c):
    CACHE.mkdir(exist_ok=True)
    c.executescript("""
    CREATE TABLE IF NOT EXISTS fresh_status(
      feed TEXT PRIMARY KEY,checked TEXT,success TEXT,error TEXT,detail TEXT);
    CREATE TABLE IF NOT EXISTS strips(
      sector INTEGER, cam INTEGER, ccd INTEGER, cadence INTEGER, url TEXT,
      digest TEXT, observed TEXT,modified TEXT, fetched TEXT, targets INTEGER,
      reason TEXT, PRIMARY KEY(sector,cam,ccd,cadence));
    CREATE INDEX IF NOT EXISTS strip_age ON strips(fetched);
    CREATE TABLE IF NOT EXISTS tica_misses (stamp integer);
    CREATE TABLE IF NOT EXISTS photometry(
      digest TEXT PRIMARY KEY, tjd REAL, flux BLOB);
    CREATE TABLE IF NOT EXISTS tile_runs(
      digest TEXT PRIMARY KEY,sector INTEGER,cam INTEGER,ccd INTEGER,
      stamp TEXT,observed TEXT,frames INTEGER,stars INTEGER,doc TEXT);
    """)


def status(c, feed, detail=None, error=None):
    now = utc()
    with c:
        c.execute(
            """INSERT INTO fresh_status VALUES (?,?,?,?,?)
          ON CONFLICT(feed) DO UPDATE SET checked=excluded.checked,error=excluded.error,
          success=coalesce(excluded.success,success),detail=coalesce(excluded.detail,detail)""",
            (
                feed,
                now,
                None if error else now,
                str(error)[:200] if error else None,
                json.dumps(detail) if detail is not None else None,
            ),
        )


def request(url, size=None):
    headers = {"User-Agent": "fOrbit/0.2 (local astronomy research)"}
    if size:
        headers["Range"] = f"bytes=0-{size - 1}"
    with urlopen(Request(url, headers=headers), timeout=35) as r:
        if size and (
            r.status != 206
            or not r.headers.get("Content-Range", "").startswith(f"bytes 0-{size - 1}/")
        ):
            raise ValueError("Archive did not honor the pixel range")
        limit = size or 8 * 2**20
        data = r.read(limit + 1)
        if len(data) > limit or (size and len(data) != size):
            raise ValueError("Invalid transfer length")
        return data, r.headers.get("Last-Modified")


def directories():
    data, _ = request(BASE)
    # Special campaigns such as s1751 are not sequential survey sectors.
    return sorted(
        {int(s) for s in re.findall(rb'href="s(0\d{3})/"', data)}, reverse=True
    )


def manifest(sector, cam, ccd):
    url = f"{BASE}s{sector:04d}/cam{cam}-ccd{ccd}/"
    data, _ = request(url)
    pattern = rf'href="(hlsp_tica_tess_ffi_s{sector:04d}-(?:o\d+-)?(\d+)-cam{cam}-ccd{ccd}_tess_v\d+_img.fits)"'
    files = {int(n): url + name for name, n in re.findall(pattern, data.decode())}
    if not files:
        raise ValueError(f"No TICA images listed in {url}")
    return files


def decode(data, cam, ccd, n):
    raw = io.BytesIO(data)
    h = fits.Header.fromfile(raw)
    if (
        h["TELESCOP"],
        h["CAMNUM"],
        h["CCDNUM"],
        h["CADENCE"],
        h["NAXIS1"],
        h["BITPIX"],
    ) != ("TESS", cam, ccd, n, 2136, -32):
        raise ValueError("Unexpected TICA exposure or layout")
    pixels = (
        np.frombuffer(data, ">f4", 80 * 2136, raw.tell())
        .reshape(80, 2136)
        .astype(float)
    )
    return h, pixels


def peaks(a):
    # Resolve isolated stellar maxima using a bright, unsaturated core.
    b = a[:, 44:2092]
    med = np.nanmedian(b)
    if not np.isfinite(med):
        return np.empty((0, 2))
    y, x = np.where(
        (b == maximum_filter(b, 5))
        & (b > med + max(12000, 10 * np.sqrt(abs(med))))
        & (b < 4000000)
    )
    if not len(y):
        return np.empty((0, 2))
    xy = np.column_stack((x + 44, y))
    dist = cKDTree(xy).query(xy, k=2)[0][:, 1]
    return xy[(dist >= 6) & (x > 6) & (x < 2041) & (y > 6) & (y < 73)]


def fetch(job):
    _, cam, ccd, n, url = job
    data, modified = request(url, SIZE)
    h, a = decode(data, cam, ccd, n)
    observed = utc(Time(h["MIDTJD"] + h["TJD_ZERO"], format="jd", scale="tdb").utc.unix)
    if observed > utc() or not modified:
        raise ValueError("Unusable exposure timestamp")
    quality = int(h["QUAL_BIT"])
    reason = None
    if quality or not h["FINE"] or h["RW_DESAT"] or h.get("WCSGDF", 0) < 0.8:
        reason = f"Pointing, WCS or quality flag {quality}"
    targets = len(peaks(a)) if not reason else 0
    digest = hashlib.sha256(data).hexdigest()
    if targets:
        temp = CACHE / (digest + ".part")
        temp.write_bytes(data)
        os.replace(temp, CACHE / digest)
    return (
        *job,
        digest,
        observed,
        utc(parsedate_to_datetime(modified).timestamp()),
        utc(),
        targets,
        reason,
    )


def order(files):
    # Cover a long time baseline first, then interleave denser samples.
    ns = sorted(files, reverse=True)
    yield ns[0]
    for step in (36, 12, 6):
        for n in ns:
            if n % step == 0 and (step == 36 or n % (36 if step == 12 else 12)):
                yield n


def cache_trim(c):
    now = time.time()
    for p in list(CACHE.iterdir()):
        if p.name.endswith(".part"):
            try:
                if now - p.stat().st_mtime > 3600:
                    p.unlink(missing_ok=True)
            except OSError:
                pass
    files = {p.name: p for p in CACHE.iterdir() if len(p.name) == 64}
    if len(files) * SIZE <= LIMIT:
        return
    known = {r[0] for r in c.execute("SELECT digest FROM strips")}
    for digest in list(files):
        if digest not in known:
            files.pop(digest).unlink(missing_ok=True)
    if len(files) * SIZE <= LIMIT:
        return
    # Never evict a sample before the photometry worker consumes it.
    excess = len(files) - LIMIT // SIZE
    for (digest,) in c.execute(
        "SELECT digest FROM strips JOIN photometry USING(digest) ORDER BY observed"
    ):
        if digest in files:
            files[digest].unlink(missing_ok=True)
            excess -= 1
            if not excess:
                return
    raise OSError("Pixel cache full, waiting for photometry")


def schedule(queues, yields):
    # Each detector gets its newest exposure before any gets a second.
    # Interleave detectors within a cadence pass to avoid starvation.
    ordered = sorted(queues, key=lambda k: -yields.get(k, 0))
    for tier in ("latest", "recent", "backfill"):
        for step in (1,) if tier == "latest" else (36, 12, 6):
            batches = []
            for key in ordered:
                jobs = queues[key][tier]
                batches.append([job for job in jobs if job[3] % step == 0])
                queues[key][tier] = [job for job in jobs if job[3] % step]
            for i in range(max(map(len, batches), default=0)):
                for batch in batches:
                    if i < len(batch):
                        yield tier, batch[i]


def partition(sector, key, files, seen):
    newest = max(files)
    queues = dict(latest=[], recent=[], backfill=[])
    for n in dict.fromkeys(order(files)):
        if (*key, n) in seen:
            continue
        tier = (
            "latest" if n == newest else "recent" if newest - n < RECENT else "backfill"
        )
        queues[tier].append((sector, *key, n, files[n]))
    return queues


def collect(c, pool):
    cache_trim(c)
    sector = directories()[0]
    start = time.monotonic()
    seen = set(
        map(
            tuple,
            c.execute("select cam,ccd,cadence from strips where sector=?", (sector,)),
        )
    )
    with c:
        c.execute("delete from tica_misses where stamp<=unixepoch()-86400")
    spent, first = c.execute("""select count(*),min(at) from (
      select unixepoch(fetched) as at from strips where unixepoch(fetched)>unixepoch()-86400
      union all select stamp from tica_misses)""").fetchone()
    backlog = c.execute("""select count(*) from strips s left join photometry p using(digest)
        where s.targets>0 and p.digest is null""").fetchone()[0]
    misses = c.execute("select count(*) from tica_misses where stamp>unixepoch()-3600").fetchone()[0]
    allowance = EXPANDED if not misses and backlog < 256 else DAILY
    budget = max(0, allowance // SIZE - spent)
    failures = []
    queues = {}
    heads = {}
    # Listings are checked even at the transfer limit. A quiet upstream and
    # local lag need different operator responses.
    for key in DETECTORS:
        try:
            files = manifest(sector, *key)
            heads[key] = max(files)
            queues[key] = partition(sector, key, files, seen)
        except Exception as exc:
            failures.append(str(exc))
    if not heads:
        raise ValueError("No usable TICA manifests")
    yields = {
        (a, b): avg
        for a, b, avg in c.execute(
            "select cam,ccd,avg(targets) from strips where sector=? and targets>0 group by cam,ccd",
            (sector,),
        )
    }
    counts = {
        tier: sum(len(v[tier]) for v in queues.values())
        for tier in ("latest", "recent", "backfill")
    }

    def publish(phase):
        status(
            c,
            "TICA",
            dict(
                sector=sector,
                phase=phase,
                detectors=len(heads),
                latest_cadence=max(heads.values()),
                matched=sum((*k, n) in seen for k, n in heads.items()),
                remaining=budget,
                allowance=allowance, pending_photometry=backlog,
                pending=dict(counts),
                reserve=RESERVE,
                next_credit=utc(first + 86400) if first else None,
                failures=len(failures),
            ),
            error=failures[-1] if failures else None,
        )

    batch = []

    def transfer(tier):
        nonlocal budget
        if shutil.disk_usage(ROOT).free < 120 * 2**30:
            raise OSError("Disk reserve")
        futures = [(job, pool.submit(fetch, job)) for job in batch]
        for job, future in futures:
            budget -= 1
            try:
                record = future.result()
            except Exception as exc:
                with c:
                    c.execute("insert into tica_misses values(unixepoch())")
                failures.append(str(exc))
                continue
            with c:
                c.execute(
                    "insert or ignore into strips values(?,?,?,?,?,?,?,?,?,?,?)", record
                )
            seen.add(job[1:4])
            counts[tier] -= 1
        batch.clear()
        if len(seen) % 30 < 3:
            cache_trim(c)
            publish("Sampling " + tier)

    current = None
    phase = "Waiting for release"
    for tier, job in schedule(queues, yields):
        if allowance>DAILY and (failures or
                (tier!="latest" and len(seen)%30<3 and
                 (DATA/"prefetch.json").exists() and
                 json.loads((DATA/"prefetch.json").read_bytes()).get("state")=="Cooling down")):
            phase="Pausing additional transfers"
            break
        if batch and current != tier:
            transfer(current)
        if len(failures) >= 8 or time.monotonic() - start > POLL:
            phase = "Resuming next poll"
            break
        floor = {"latest": 0, "recent": len(DETECTORS), "backfill": RESERVE}[tier]
        if budget <= floor:
            phase = (
                "Reserving bandwidth for new exposures"
                if budget
                else "Daily transfer budget reached"
            )
            break
        if tier != current:
            publish("Sampling " + tier)
        current = tier
        batch.append(job)
        if len(batch) >= min(3, budget - floor):
            transfer(tier)
    if batch:
        transfer(current)
    cache_trim(c)
    publish(phase)
    if failures:
        raise ValueError(f"{len(failures)} deferred TICA requests. {failures[-1]}")


def main():
    lock = (DATA / "tica.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    c = connect()
    setup(c)
    with ThreadPoolExecutor(max_workers=3) as pool:
        while True:
            start = time.monotonic()
            try:
                if shutil.disk_usage(ROOT).free < 120 * 2**30:
                    raise OSError("Disk reserve")
                collect(c, pool)
                time.sleep(max(5, POLL - (time.monotonic() - start)))
            except Exception as e:
                traceback.print_exc()
                status(c, "TICA", error=e)
                time.sleep(300)


if __name__ == "__main__":
    main()
