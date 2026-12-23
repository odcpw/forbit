"""The queue persists compact first-pass records. Full evidence stays content-addressed."""

import fcntl
import gzip
import hashlib
from contextlib import ExitStack, contextmanager
from email.utils import parsedate_to_datetime
from urllib.error import HTTPError
from urllib.parse import urlsplit
import json
import os
import re
import shutil
import sqlite3
import sys
import tempfile
import time
import zipfile
from pathlib import Path
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "engine"))
import archive as _archive
import forbit as fb
from archive import RAW, ROOT, RUNS, sha, utc, write_json

DATA = ROOT / "station"
DATA.mkdir(exist_ok=True)
DB = DATA / "index.db"


def atomic_write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        tmp = f.name
        try:
            f.write(data)
        except Exception:
            os.unlink(tmp)
            raise
    try:
        os.replace(tmp, path)
    except Exception:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise


def archive_sources(files):
    sources = {p.name: sha(p) for p in files}
    dest = DATA / "versions" / fb.identity(sources)
    dest.mkdir(parents=True, exist_ok=True)
    for path in files:
        target = dest / path.name
        if not target.exists():
            atomic_write(target, path.read_bytes())
        if sha(target) != sources[path.name]:
            raise ValueError("changed source " + path.name)
    return sources


class ArchiveUnavailable(OSError):
    """The service returned an error document with a successful HTTP status."""


def skybot_ok(data):
    # LTE defines both 0 and -1 as errors. Even a successful ticket alone
    # cannot establish an empty cone. Require the basic table header.
    lines = data.splitlines()
    return bool(
        lines
        and lines[0].strip() == b"# Flag: 1"
        and any(re.match(rb"^#\s*Num\s*\|\s*Name\s*\|", l) for l in lines[1:4])
    )


def _validate_extra(path, kind, url=""):
    if kind == "zip":
        with zipfile.ZipFile(path) as z:
            if not z.namelist():
                raise ValueError("empty zip archive")
    elif kind == "text" and (
        listing := re.fullmatch(
            r"https://archive\.stsci\.edu/missions/kepler/target_pixel_files/[0-9]{4}/([0-9]{9})/",
            url,
        )
    ):
        # MAST serves target-pixel directories as HTML. Require a matching
        # file link, keeping generic HTML error pages out of the text cache.
        if not re.search(
            r'href="kplr' + listing[1] + r'-[0-9]+_lpd-targ\.fits\.gz"',
            path.read_text(),
        ):
            raise ValueError("Missing Kepler target-pixel links")
        return "kepler_directory"
    elif kind in ("table", "text"):
        with path.open("rb") as stream:
            head = stream.read(4096).lstrip()
            first = head.partition(b"\n")[0].rstrip()
        if kind == "table" and url.startswith("https://irsa.ipac.caltech.edu/ibe/search/ztf/"):
            # A header-only CSV is a legitimate empty result. A VOTable
            # QUERY_STATUS error must never pin the URL to an outage page.
            if not first.startswith(b"in_row_id,"):
                raise ArchiveUnavailable("IRSA did not return a ZTF table")
        if kind == "text" and url.startswith("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?"):
            if not skybot_ok(head):
                raise ArchiveUnavailable("SkyBoT cone unavailable")
        head = head.lower()
        if not head or head.startswith((b"<!doctype", b"<html")):
            raise ValueError(f"invalid {kind} response")
    elif kind == "kepler_tpf":
        head = path.read_bytes()[:8]
        if len(head) < 6:
            raise ValueError("empty TPF file")
        if head[:2] == b"\x1f\x8b":
            with gzip.open(path, "rb") as gz:
                if not gz.read(6).startswith(b"SIMPLE"):
                    raise ValueError("invalid gzipped TPF")
        elif not head.startswith(b"SIMPLE"):
            raise ValueError("invalid TPF")
    return kind


@contextmanager
def archive_budget(url, *, lab=False):
    """Pace actual requests across processes. Kernel locks release on crash."""
    host = urlsplit(url).hostname or ""
    tess = host == "mast.stsci.edu" and urlsplit(url).path.startswith("/tesscut/")
    if not tess and not lab:
        yield
        return
    interval = 0.5 if tess else 3.0
    folder = DATA / "pacing"
    folder.mkdir(exist_ok=True)
    name = hashlib.sha256(host.encode()).hexdigest()[:20]
    # One lock per live transfer, one short lock for the shared start clock.
    with ExitStack() as stack:
        slots = [stack.enter_context((folder / f"{name}-{i}").open("a"))
                 for i in range(3 if tess else 1)]
        clock = stack.enter_context((folder / name).open("a+"))

        def reserve(delay, force=False):
            fcntl.flock(clock, fcntl.LOCK_EX)
            try:
                clock.seek(0)
                due = float(clock.read() or 0)
                now = time.time()
                if due > now and not force:
                    return due - now
                clock.seek(0)
                clock.truncate()
                clock.write(str(max(due, now + delay)))
                clock.flush()
                return 0
            finally:
                fcntl.flock(clock, fcntl.LOCK_UN)

        while True:
            for slot in slots:
                try:
                    fcntl.flock(slot, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except BlockingIOError:
                    continue
            else:
                time.sleep(0.2)
                continue
            break
        while delay := reserve(interval):
            time.sleep(delay)
        try:
            yield
        except HTTPError as exc:
            if exc.code in (429, 503):
                value = exc.headers.get("Retry-After", "")
                delay = 90
                if value.isdecimal():
                    delay = max(delay, int(value))
                elif value:
                    try:
                        delay = max(delay, parsedate_to_datetime(value).timestamp() - time.time())
                    except (ValueError, TypeError, OverflowError):
                        pass
                reserve(delay, force=True)
            raise


def evidence_files(inputs):
    """Rehydrate watch ZIPs before applying the engine's usual digest checks."""
    from cutouts import ensure
    from retention import lease, restore

    for item in inputs.values():
        lease(RAW, item)
        ensure(RAW, item)
        if not (RAW / item["sha256"]).exists():
            restore(ROOT, item["sha256"])
    return fb.files(inputs)


def cached_extra(url, kind):
    """Validate a station cache entry without ever starting a transfer."""
    record = _archive.pointer(url)
    if record.is_file():
        try:
            item = json.loads(record.read_text())
            digest = item.get("sha256", "")
        except (OSError, ValueError, AttributeError):
            return None
        if kind == "zip" and item.get("url") == url:
            from cutouts import ensure

            # A corrupt cold master must not trigger a replacement download.
            ensure(RAW, item)
        try:
            path = RAW / digest
            if (
                isinstance(digest, str)
                and re.fullmatch(r"[a-f0-9]{64}", digest)
                and item.get("url") == url
                and path.is_file()
                and sha(path) == digest
            ):
                _validate_extra(path, kind, url)
                return item
        except (OSError, ValueError, zipfile.BadZipFile):
            pass
    return None


def get(url, kind="fits", refresh=False):
    # Only an intentional retirement authorizes network restoration. A
    # corrupt or accidentally missing original remains a hard failure.
    if not refresh and kind in ("fits", "zip"):
        ptr = _archive.pointer(url)
        if ptr.is_file():
            item = json.loads(ptr.read_bytes())
            key = item.get("sha256", "")
            if kind == "fits" and item.get("url") == url:
                from retention import lease

                lease(RAW, item)
            if (
                item.get("url") == url
                and isinstance(key, str)
                and re.fullmatch("[a-f0-9]{64}", key)
                and not (RAW / key).exists()
                and not (ROOT / "packed-tess" / key).exists()
            ):
                from retention import restore

                restore(ROOT, key)
    if kind in ("fits", "json", "csv"):
        return _archive.get(url, kind, refresh=refresh)
    if not refresh and (item := cached_extra(url, kind)) is not None:
        return item
    for attempt in range(3):
        if shutil.disk_usage(ROOT).free < 2 * 1024**3:
            raise OSError("Less than 2 GiB free. Download paused.")
        with tempfile.NamedTemporaryFile(dir=RAW, delete=False) as temp:
            path = Path(temp.name)
        try:
            with (
                archive_budget(url),
                urlopen(
                    Request(
                        url,
                        headers={"User-Agent": "fOrbit/0.1 (local astronomy research)"},
                    ),
                    timeout=180,
                ) as reply,
                path.open("wb") as f,
            ):
                while chunk := reply.read(256 * 1024):
                    if f.tell() + len(chunk) > 128 * 1024**2:
                        raise ValueError("Object over 128 MiB")
                    f.write(chunk)
                size = reply.headers.get("Content-Length")
                if size and f.tell() != int(size):
                    raise OSError("Incomplete download")
            validated_kind = _validate_extra(path, kind, url)
            return _archive.ingest(path, url, validated_kind)
        except ArchiveUnavailable:
            # Defer to the queue. Repeating the same outage immediately
            # would increase pressure on an already unavailable service.
            raise
        except (OSError, ValueError, zipfile.BadZipFile):
            if attempt == 2:
                raise
            time.sleep(3 * (attempt + 1))
        finally:
            path.unlink(missing_ok=True)


def connect():
    c = sqlite3.connect(DB, timeout=30)
    c.row_factory = sqlite3.Row
    c.executescript("""
    PRAGMA journal_mode=WAL;
    CREATE TABLE IF NOT EXISTS jobs(
      lane TEXT, key TEXT, rank REAL, args TEXT, attempts INTEGER DEFAULT 0,
      due REAL DEFAULT 0, finished REAL, error TEXT, PRIMARY KEY(lane,key));
    CREATE INDEX IF NOT EXISTS ready ON jobs(lane,rank DESC) WHERE finished IS NULL;
    CREATE TABLE IF NOT EXISTS records(
      id TEXT PRIMARY KEY, name TEXT, source TEXT, stamp TEXT, ra REAL, dec REAL,
      status TEXT, period REAL, tracks INTEGER, review INTEGER, score REAL, names TEXT);
    CREATE INDEX IF NOT EXISTS recent ON records(stamp DESC);
    CREATE TABLE IF NOT EXISTS checks(
      id TEXT, kind TEXT, digest TEXT, summary TEXT, PRIMARY KEY(id,kind));
    CREATE TABLE IF NOT EXISTS screens(
      id TEXT PRIMARY KEY,kic TEXT UNIQUE,stamp TEXT,trials INTEGER,seconds REAL,fetch REAL,
      promoted INTEGER,audit INTEGER,doc TEXT);
    CREATE TABLE IF NOT EXISTS controls(
      kic TEXT,iteration INTEGER,trials INTEGER,seconds REAL,stamp TEXT,doc TEXT,
      PRIMARY KEY(kic,iteration));
    CREATE INDEX IF NOT EXISTS failed ON jobs(lane) WHERE finished IS NULL AND attempts>0;
    CREATE INDEX IF NOT EXISTS byname ON records(name);
    CREATE TABLE IF NOT EXISTS cursor(lane TEXT PRIMARY KEY, pos INTEGER);
    """)
    return c


def push(c, lane, key, rank, args):
    c.execute(
        "INSERT OR IGNORE INTO jobs(lane,key,rank,args) VALUES (?,?,?,?)",
        (lane, str(key), rank, json.dumps(args)),
    )


def fieldkey(p):
    return f"{p['date']} {p['ra']:.5f} {p['dec']:.5f} {p['size']:.3f}"


def index(c, path):
    doc = fb.read(path)
    p, r = doc["params"], doc["result"]
    if p.get("mode", "observed") != "observed":
        return
    star = "kic" in p
    lane = "kepler" if star else "ztf"
    tracks = r.get("tracks", [])
    key = str(p["kic"]) if star else fieldkey(p)
    names = " ".join(m["name"] for t in tracks for m in t["matches"])
    review = int(r["status"] == "Needs review") if star else int(r["unmatched"] > 0)
    id = path.stem
    c.execute(
        "INSERT OR IGNORE INTO records VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",
        (
            id,
            r["title"],
            lane,
            doc["created"],
            r["ra"] if star else p["ra"],
            r["dec"] if star else p["dec"],
            r["status"],
            r.get("period"),
            len(tracks),
            review,
            r.get("score", 0),
            names,
        ),
    )
    if star:
        c.execute(
            "DELETE FROM records WHERE name=? AND id IN (SELECT id FROM screens WHERE kic=?)",
            (r["title"], key),
        )
        c.execute(
            "UPDATE jobs SET finished=?,error=NULL WHERE lane='confirm' AND key=?",
            (time.time(), key),
        )
    push(c, lane, key, 0, p)
    c.execute(
        "UPDATE jobs SET finished=?,error=NULL WHERE lane=? AND key=?",
        (time.time(), lane, key),
    )
    if "period" in r:
        push(c, "gpu", id, 100 * review + (90 if r["kic"] in fb.CONTROL else 1), {})
        if review or r["kic"] in fb.CONTROL:
            for kind in ("pixel", "tess"):
                push(
                    c,
                    "vet",
                    kind + id,
                    100 * review + (30 if kind == "pixel" else 10),
                    dict(id=id, kind=kind),
                )
    if tracks:
        push(c, "vet", "sky" + id, 15 + 100 * review, dict(id=id, kind="sky"))
        push(c, "orbits", id, 100 * review + 1, {})
        # Seek the predicted location on adjacent nights before expanding the survey.
        from datetime import date, timedelta
        import math

        for i, t in enumerate(tracks):
            if t["matches"] and (i or not names.startswith("85008 ")):
                continue
            a = t["observations"][0]
            for days in [-3, -1, 1, 2, -2, 3]:
                ra = (
                    a["ra"] + t["east"] * days / 150 / math.cos(math.radians(a["dec"]))
                ) % 360
                dec = a["dec"] + t["north"] * days / 150
                if abs(dec) > 70:
                    continue
                q = dict(
                    ra=round(ra, 4),
                    dec=round(dec, 4),
                    date=str(date.fromisoformat(p["date"]) + timedelta(days=days)),
                    size=0.32,
                )
                push(
                    c,
                    "ztf",
                    fieldkey(q),
                    40 + 20 * int(not t["matches"]) - abs(days),
                    q,
                )


def sync(c):
    ids = {r[0] for r in c.execute("SELECT id FROM records")}
    with c:
        for path in sorted(RUNS.glob("*.json"), key=lambda p: p.stat().st_mtime):
            if path.stem not in ids:
                index(c, path)


def store(c, id, kind, summary, inputs=None):
    files = [HERE / "common.py", HERE / ("gpu.py" if kind == "gpu" else "follow.py")]
    if kind == "gpu":
        files.append(HERE / "fold.cu")
    sources = archive_sources(files)
    record = dict(
        run=id,
        kind=kind,
        utc=utc(),
        source=sources,
        versions=fb.versions(),
        result=summary,
        inputs=inputs or {},
    )
    digest = fb.identity(record)
    write_json(DATA / (digest + ".json"), record)
    with c:
        c.execute(
            "INSERT OR REPLACE INTO checks VALUES(?,?,?,?)",
            (id, kind, digest, json.dumps(summary, allow_nan=False)),
        )
