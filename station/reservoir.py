"""Bounded, replaceable data for background searches. No writes to the survey index."""

import fcntl
import hashlib
import json
import shutil
import sqlite3
import time
import zlib
from contextlib import closing, contextmanager

from common import DATA, DB, ROOT, utc, write_json

HOME = DATA / "reservoir"
GB = 10**9
CAP = 12 * GB
# Hard database caps, leaving at least 1.75 GB for transaction journals and metadata.
LIMITS = {
    "kepler": 2_500_000_000,
    "k2": 1_250_000_000,
    "ztf": 1500_000_000,
    "rubin": 1500_000_000,
    "analysis": GB,
    "comparison": 800_000_000,
    "context": 200_000_000,
    "wavelengths": 500_000_000,
    "colours": 600_000_000,
    "secondary": 150_000_000,
}


def path(name):
    return HOME / (name + ".sqlite")


def lock(name):
    HOME.mkdir(exist_ok=True, mode=0o700)
    handle = (HOME / (name + ".lock")).open("a")
    fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    return handle


def writable():
    from archive_space import archive_has_room
    return shutil.disk_usage(ROOT).free > 140 * 2**30 and archive_has_room(ROOT, bulk=True)


def read(path):
    return sqlite3.connect(f"file:{path}?mode=ro", uri=True, timeout=5)


def database(name):
    c = sqlite3.connect(path(name), timeout=12)
    size = c.execute("pragma page_size").fetchone()[0]
    maximum = LIMITS[name] // size
    if c.execute(f"pragma max_page_count={maximum}").fetchone()[0] > maximum:
        raise OSError("Storage allowance exceeded")
    c.execute("pragma journal_mode=delete")
    c.execute("pragma temp_store=memory")
    return c


def used(c):
    return c.execute(
        "select (page_count-freelist_count)*page_size from pragma_page_count,pragma_freelist_count,pragma_page_size"
    ).fetchone()[0]


@contextmanager
def admission():
    """Serialize new study enrollment and rotation without holding a survey DB lock."""
    with (HOME / "enrollment.lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def trim(c, name, table, batch):
    if used(c) <= LIMITS[name] * 0.96:
        return
    with admission():
        rotate(c, name, table, batch)


def protected(name):
    pinned = set()
    if name == "kepler" and path("comparison").is_file():
        with closing(read(path("comparison"))) as study:
            pinned.update(
                x[0]
                for x in study.execute(
                    "select digest from hosts where record is null or (eligible=1 and not exists(select 1 from final))"
                )
            )
    if name == "kepler" and path("analysis").is_file():
        with closing(read(path("analysis"))) as research:
            pinned.update(
                row[0]
                for row in research.execute(
                    "select digest from blind where doc is null"
                )
            )
    return pinned


def rotate(c, name, table, batch):
    while used(c) > LIMITS[name] * 0.96:
        # The research worker can be paused much longer than the intake worker.
        # A pending blind host may never be replaced with an easier arrival.
        pinned = protected(name)
        oldest = c.execute(
            f"select rowid,digest from {table} order by rowid limit ?",
            (batch + len(pinned),),
        )
        evict = [(i,) for i, digest in oldest if digest not in pinned][:batch]
        if not evict:
            raise OSError("No replaceable entries within storage limit")
        with c:
            c.executemany(f"delete from {table} where rowid=?", evict)


def status(name, state, **fields):
    write_json(HOME / (name + ".json"), dict(stamp=utc(), state=state, **fields))


def curves(name):
    c = database(name)
    c.execute("""create table if not exists curves(
             k text unique,stamp text,digest text unique,origin text,bytes integer,data blob)""")
    return c


def retain(c, name, k, raw, origin):
    trim(c, name, "curves", 12)
    digest = hashlib.sha256(raw).hexdigest()
    with c:
        c.execute(
            "insert or ignore into curves values(?,?,?,?,?,?)",
            (k, utc(), digest, origin, len(raw), zlib.compress(raw, 1)),
        )


def report(c, name, state, **info):
    count = c.execute("select count(*) from curves").fetchone()[0]
    status(name, state, items=count, used=used(c), **info)


def bound_replays():
    """Only expendable shadow replays rotate. Keep both high water marks and all trial evidence."""
    if not path("analysis").is_file() or path("analysis").stat().st_size < 750_000_000:
        return
    with closing(database("analysis")) as db:
        while used(db) > 700_000_000:
            with db:
                changed = db.execute("""delete from measured where rowid in (
                    select rowid from measured where rowid not in (
                        select max(rowid) from measured group by mission,version
                    ) order by rowid limit 2048)""").rowcount
            if not changed:
                break


def capture():
    import reserve
    import stitched

    guard = lock("kepler")
    c = curves("kepler")
    seen = {k for (k,) in c.execute("select k from curves")}
    # Import old retained candidates once. This selected population is development data.
    with closing(read(DB)) as index:
        old = [
            (k, ident)
            for k, ident in index.execute(
                "select kic,id from screens order by stamp desc"
            )
            if k not in seen and stitched.available(DATA / "shortlist" / (ident + ".fits"))
        ]
    last = maintenance = 0
    while guard:
        if time.monotonic() - maintenance > 600:
            bound_replays()
            maintenance = time.monotonic()
        if not writable():
            report(c, "kepler", "Storage pause")
            time.sleep(60)
            continue
        waiting = [i for i in reserve.inventory() if i.kic not in seen]
        for i in waiting[:24]:
            try:
                retain(c, "kepler", i.kic, i.read(), "rolling")
            except FileNotFoundError:
                continue
            seen.add(i.kic)
        # Keep a single writer and always admit current observations first.
        if len(waiting) < 24:
            for _ in range(min(len(old), 8)):
                k, ident = old.pop()
                if k in seen:
                    continue
                path = DATA / "shortlist" / (ident + ".fits")
                try:
                    raw = stitched.read(path)
                except FileNotFoundError:
                    continue
                with closing(read(DB)) as index:
                    row = index.execute(
                        "select doc from screens where id=?", (ident,)
                    ).fetchone()
                if (
                    row
                    and hashlib.sha256(raw).hexdigest()
                    == json.loads(row[0])["result"]["sha256"]
                ):
                    retain(c, "kepler", k, raw, "shortlist")
                    seen.add(k)
        if time.monotonic() - last >= 10:
            report(c, "kepler", "Capturing", backfill=len(old))
            last = time.monotonic()
        time.sleep(0.2 if waiting or old else 5)


if __name__ == "__main__":
    capture()
