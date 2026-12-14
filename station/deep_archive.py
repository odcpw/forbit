"""Bounded, CPU-only sampling of public survey fields and candidate surroundings."""

import hashlib
import inspect
import json
import random
import xml.etree.ElementTree as ET
import math
import socket
import time
import zlib
from contextlib import closing
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

import reservoir as store
import wavelengths as wave
from common import DATA, RAW, archive_budget, archive_sources, fb, sha, utc

NAME = "wavelengths"
READERS = (Path(__file__), Path(wave.__file__))
VERSION = fb.identity({p.name: sha(p) for p in READERS})
DAY = 1_600_000_000
INTERVAL = 210
LANES = ("Infrared", "Companions", "Fading")
SERVICES = (
    "Gaia DR3",
    "Pan-STARRS",
    "eROSITA",
    "LoTSS DR3",
    "VLASS",
    "Chandra",
    "GALEX",
    "NVSS",
    "XMM-Newton",
    "ATLAS variables",
)


def sampling():
    # Unrelated catalogue and image readers may evolve. Record every full
    # collector hash too, but freeze the DESI acquisition and geometry.
    return fb.identity(
        {
            f.__name__: hashlib.sha256(inspect.getsource(f).encode()).hexdigest()
            for f in (
                directory,
                start,
                wave.desi,
                wave.source,
                wave.scalar,
                wave.xyz,
                wave.vectors,
            )
        }
    )


def init(c):
    c.executescript("""
    create table if not exists fields(id integer primary key autoincrement, kind text, tag text unique,
       ra real,dec real,started integer, closed integer, version text, pairs blob);
    create table if not exists products(field int, source text, stamp text, total int, usable int,
        capped int, products blob, primary key(field,source));
    create table if not exists downloads(field int, source text, url text, stamp text, hash text, raw blob);
    create index if not exists downloads_field on downloads(field);
    create table if not exists traffic(ts integer, host text, bytes int);
    create index if not exists accounting on traffic(ts);
    create table if not exists services(source text primary key, successes int default 0, total int default 0,
         usable int default 0, failures int default 0, streak int default 0, next int default 0, last text, error text);
    create table if not exists directories(program text, folder int, pixels text, primary key(program,folder));
    create table if not exists settings(k text primary key,v integer);
    create table if not exists readers(version text primary key,sampling text);
    insert or ignore into settings values('sequence',0);
    """)
    with c:
        c.execute("insert or ignore into readers values(?,?)", (VERSION, sampling()))


def pack(obj):
    return zlib.compress(
        json.dumps(obj, allow_nan=False, separators=(",", ":")).encode(), 3
    )


def unpack(blob):
    return json.loads(zlib.decompress(blob))


def traffic(c):
    return c.execute(
        "select coalesce(sum(bytes),0) from traffic where ts>unixepoch()-86400"
    ).fetchone()[0]


class Pause(Exception):
    pass


class Fetch:
    def __init__(self, c):
        self.c = c
        self.files = []
        self.cache = {}

    def __call__(self, url, limit=4000000):
        host = urlsplit(url).hostname
        c = self.c
        if url in self.cache:
            row = self.cache[url]
            h = row["sha256"]
            path = RAW / h
            if path.is_file() and path.stat().st_size <= limit:
                raw = path.read_bytes()
                if hashlib.sha256(raw).hexdigest() == h:
                    self.files.append((url, row["accessed"], h, raw))
                    return raw
        if traffic(c) + limit > DAY or not store.writable():
            raise Pause()
        last = c.execute(
            "select max(ts) from traffic where host=?", (host,)
        ).fetchone()[0]
        if last:
            time.sleep(max(0, last + 5 - time.time()))
        # Charge a full request when a transfer breaks mid-read.
        n = 0
        try:
            request = Request(
                url, headers={"User-Agent": "fOrbit/1 public archive research"}
            )
            with (
                archive_budget(url, lab=True),
                urlopen(request, timeout=100 if "neowiser" in url else 38) as response,
            ):
                if response.status != 200 or urlsplit(response.url).scheme != "https":
                    raise ValueError("Unexpected archive response")
                if int(response.headers.get("Content-Length") or 0) > limit:
                    raise ValueError("Oversize product")
                n = limit
                raw = response.read(limit + 1)
                n = len(raw)
                if (
                    not n
                    or n > limit
                    or (
                        response.headers.get("Content-Length")
                        and n != int(response.headers["Content-Length"])
                    )
                ):
                    raise ValueError("Empty, incomplete or oversize product")
        finally:
            with c:
                c.execute("insert into traffic values(unixepoch(),?,?)", (host, n))
        self.files.append((url, utc(), hashlib.sha256(raw).hexdigest(), raw))
        return raw


def directory(c, fetch, n):
    # Alternate main bright and dark releases, permute HEALPix directory order.
    program = ("bright", "dark")[n % 2]
    folders = list(range(492))
    random.Random("DESI DR1/" + program).shuffle(folders)
    for j in range(8):
        folder = folders[(n // 2 + j) % len(folders)]
        existing = c.execute(
            "select pixels from directories where program=? and folder=?",
            (program, folder),
        ).fetchone()
        if existing:
            pixels = json.loads(existing[0])
        else:
            prefix = f"{wave.PREFIX}{program}/{folder}/"
            listing = ET.fromstring(
                fetch(f"{wave.S3}?list-type=2&prefix={prefix}&delimiter=/", 150000)
            )
            if (
                listing.findtext("{*}Prefix") != prefix
                or listing.findtext("{*}IsTruncated") != "false"
            ):
                raise ValueError("Incomplete DESI directory listing")
            pixels = []
            for item in listing.findall("{*}CommonPrefixes/{*}Prefix"):
                pixel = int(item.text.removeprefix(prefix).rstrip("/"))
                if pixel // 100 != folder or not 0 <= pixel < 49152:
                    raise ValueError("Unexpected DESI pixel")
                pixels.append(pixel)
            pixels = sorted(set(pixels))
            with c:
                c.execute(
                    "insert into directories values(?,?,?)",
                    (program, folder, json.dumps(pixels)),
                )
        random.Random(f"{program}/{folder}").shuffle(pixels)
        for pix in pixels:
            tag = f"{program}/{pix}"
            if not c.execute("select 1 from fields where tag=?", (tag,)).fetchone():
                return tag
    raise ValueError("No unvisited field in sampled directories")


def laboratory(c, n):
    # Only previously fetched public catalogue coordinates, never Kepler trial rows or scores.
    lane = LANES[n % 3]
    with closing(store.read(store.DB)) as index:
        rows = index.execute(
            "select target,digest from lab_result where lane=? order by target", (lane,)
        ).fetchall()
    random.Random(lane + "/public-sky").shuffle(rows)
    for target, h in rows:
        tag = lane + " " + target
        if c.execute("select 1 from fields where tag=?", (tag,)).fetchone():
            continue
        row = fb.read(DATA / "lab" / (h + ".json"))["evidence"]["row"]
        point = wave.source(target, row["ra"], row["dec"], parent=h, lane=lane)
        return tag, dict(ra=point["ra"], dec=point["dec"], rows=[point], received=1)
    raise ValueError("No available catalogue targets")


def ready(c, name):
    return not c.execute(
        "select 1 from services where source=? and next>unixepoch()", (name,)
    ).fetchone()


def failed(c, name, exc):
    if isinstance(exc, HTTPError):
        error = "HTTP " + str(exc.code)
    elif isinstance(exc, (socket.timeout, TimeoutError)):
        error = "Timed out"
    else:
        error = type(exc).__name__ + " " + str(exc)[:90]
    print(name, error, flush=True)
    with c:
        c.execute("insert or ignore into services(source) values(?)", (name,))
        retries = c.execute(
            "select streak from services where source=?", (name,)
        ).fetchone()[0]
        delay = min(21600, 600 * 2 ** min(6, retries))
        if isinstance(exc, HTTPError) and exc.code in (429, 503):
            retry = exc.headers.get("Retry-After", "")
            delay = max(delay, 1800, int(retry) if retry.isdigit() else 0)
        c.execute(
            "update services set streak=streak+1,failures=failures+1,next=unixepoch()+?,error=? where source=?",
            (delay, error, name),
        )


def trim(c):
    while store.used(c) > store.LIMITS[NAME] * 0.86:
        old = c.execute(
            "select id from fields where closed is not null and pairs is not null order by id limit 1"
        ).fetchone()
        if not old:
            raise Pause()
        # Keep the visit register. Only fully closed, replaceable products rotate.
        with c:
            c.execute("delete from downloads where field=?", old)
            c.execute("delete from products where field=?", old)
            c.execute("update fields set pairs=null where id=?", old)


def record(c, i, name, item, files):
    n = len(item["rows"])
    c.execute(
        "insert into products values(?,?,?,?,?,?,?)",
        (
            i,
            name,
            utc(),
            item["received"],
            n,
            int(item.get("capped", False)),
            pack(item),
        ),
    )
    c.executemany(
        "insert into downloads values(?,?,?,?,?,?)",
        [(i, name, url, ts, h, zlib.compress(raw, 1)) for url, ts, h, raw in files],
    )
    name = name.partition("@")[0]
    c.execute("insert or ignore into services(source) values(?)", (name,))
    c.execute(
        """update services set successes=successes+1,total=total+?,usable=usable+?,streak=0,
                     next=0,error=null,last=? where source=?""",
        (item["received"], n, utc(), name),
    )


def start(c, n):
    fetch = Fetch(c)
    # Fixed reference fields exercise both hemispheres and two infrared releases.
    if n == 0:
        tag = "dark/9012"
        item = wave.desi(tag, fetch)
        name, kind = "DESI", "Reference"
    elif n == 1:
        tag = "Chandra Deep Field South"
        item = dict(ra=53.125, dec=-27.8, rows=[], received=0)
        name, kind = "target", "Reference"
    elif n == 2:
        tag = "Infrared reference field"
        ra, dec = 238.40762, 40.47922
        item = dict(ra=ra, dec=dec, rows=[wave.source(tag, ra, dec)], received=1)
        name, kind = "target", "Reference"
    elif n % 2 == 0:
        tag = directory(c, fetch, (n - 4) // 2)
        item = wave.desi(tag, fetch)
        name, kind = "DESI", "DESI"
    else:
        tag, item = laboratory(c, (n - 3) // 2)
        name, kind = "target", "Catalogue"
    with c:
        i = c.execute(
            "insert into fields(kind,tag,ra,dec,started,version) values(?,?,?,?,unixepoch(),?)",
            (kind, tag, item["ra"], item["dec"], VERSION),
        ).lastrowid
        record(c, i, name, item, fetch.files)
    return i


def status(c, state):
    health = {
        k: dict(
            fields=n,
            received=total,
            rows=used,
            errors=fail,
            stamp=t,
            retry=utc(due) if due else None,
            error=msg,
        )
        for k, n, total, used, fail, t, due, msg in c.execute(
            "select source,successes,total,usable,failures,last,next,error from services where source!='target'"
        )
    }
    count = c.execute(
        "select count(*) from fields where closed is not null and closed>0"
    ).fetchone()[0]
    store.status(
        NAME,
        state,
        used=store.used(c),
        bytes24=traffic(c),
        limit24=DAY,
        services=health,
        closed=count,
        version=VERSION,
        promoted=False,
    )


def process(c, i):
    kind, tag, ra, dec = c.execute(
        "select kind,tag,ra,dec from fields where id=?", (i,)
    ).fetchone()
    groups = {
        s: unpack(blob)
        for s, blob in c.execute(
            "select source,products from products where field=?", (i,)
        )
    }
    order = list(SERVICES)
    footprint = None
    if "DESI" in groups:
        chord = max(
            math.dist(p, wave.xyz(ra, dec))
            for p in wave.vectors(groups["DESI"]["rows"])
        )
        footprint = round(math.degrees(2 * math.asin(chord / 2)) + 0.02, 5)
    if tag == "Infrared reference field":
        order[1:1] = ["SPHEREx DR1", "SPHEREx QR3"]
        band = 3.32
    elif kind == "Catalogue":
        n = c.execute(
            "select count(*) from fields where kind='Catalogue' and id<?", (i,)
        ).fetchone()[0]
        release = ("SPHEREx DR1", "SPHEREx QR3")[n % 2]
        order.append("NEOWISE")
        if tag.startswith("Infrared "):
            order.extend(f"{release}@{w}" for w in (0.99, 1.39, 1.95, 2.92, 3.82, 4.54))
        else:
            order.append(release)
        band = (1.24, 2.17, 3.32, 4.50)[(n // 2) % 4]
    for name in order:
        service, _, query = name.partition("@")
        if name in groups or not ready(c, service):
            continue
        trim(c)
        status(c, "Querying " + service)
        fetch = Fetch(c)
        try:
            if name.startswith("SPHEREx "):
                block = wave.spherex(
                    ra,
                    dec,
                    service.lower().replace(" ", "_"),
                    float(query) if query else band,
                    fetch,
                )
                block["query_um"] = float(query) if query else band
            elif name == "NEOWISE":
                parent = groups["target"]["rows"][0]["data"]["parent"]
                fetch.cache = {
                    r["url"]: r
                    for r in fb.read(DATA / "lab" / (parent + ".json"))["inputs"]
                }
                block = wave.neowise(ra, dec, fetch)
            else:
                try:
                    block = wave.catalogue(name, ra, dec, fetch, footprint=footprint)
                except wave.TableUnavailable:
                    # A mirror can return HTTP 200 with an unreachable database.
                    # Never retry an HTTP rate limit or keep an unconfirmed table.
                    print(name, "trying alternate VizieR mirror", flush=True)
                    time.sleep(5)
                    fetch = Fetch(c)
                    block = wave.catalogue(
                        name,
                        ra,
                        dec,
                        fetch,
                        mirror=wave.VIZ_ALTERNATE,
                        footprint=footprint,
                    )
                    block["mirror"] = wave.VIZ_ALTERNATE
        except Pause:
            raise
        except Exception as exc:
            failed(c, service, exc)
            continue
        with c:
            record(c, i, name, block, fetch.files)
        groups[name] = block
        time.sleep(1.5)
    pairs = wave.associations(groups)
    with c:
        c.execute(
            "update fields set pairs=?,closed=unixepoch() where id=?", (pack(pairs), i)
        )
    print(
        "Closed field",
        i,
        kind,
        len(groups),
        "sources",
        sum(len(g["rows"]) for g in groups.values()),
        "rows",
        flush=True,
    )
    status(c, "Waiting")


def run():
    lock = store.lock(NAME)
    if fb.identity(archive_sources(READERS)) != VERSION:
        raise ValueError("Readers changed while starting")
    c = store.database(NAME)
    init(c)
    while lock:
        with c:
            c.execute("delete from traffic where ts<=unixepoch()-86400")
        try:
            if not store.writable() or traffic(c) + 16000000 > DAY:
                raise Pause()
            trim(c)
            field = c.execute(
                "select id,version from fields where closed is null order by id limit 1"
            ).fetchone()
            if field:
                if field[1] != VERSION:
                    # Do not mix a partial run with a new parser.
                    with c:
                        c.execute("delete from downloads where field=?", (field[0],))
                        c.execute("delete from products where field=?", (field[0],))
                        c.execute("update fields set closed=0 where id=?", (field[0],))
                    continue
                process(c, field[0])
                continue
            seq = c.execute("select v from settings where k='sequence'").fetchone()[0]
            due = c.execute("select max(started) from fields").fetchone()[0]
            if due and seq > 4 and time.time() - due < INTERVAL:
                status(c, "Waiting")
                time.sleep(30)
                continue
            with c:
                c.execute("update settings set v=v+1 where k='sequence'")
            name = "DESI" if seq % 2 == 0 and seq != 2 else "target"
            if not ready(c, name):
                time.sleep(20)
                continue
            try:
                status(c, "Selecting a field")
                i = start(c, seq)
            except Pause:
                raise
            except Exception as exc:
                failed(c, name, exc)
                time.sleep(30)
                continue
            process(c, i)
        except Pause:
            status(
                c,
                "Storage pause" if not store.writable() else "Transfer budget reached",
            )
            time.sleep(90)


if __name__ == "__main__":
    run()
