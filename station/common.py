"""The queue persists compact first-pass records. Full evidence stays content-addressed."""

import json
import sqlite3
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "engine"))
import forbit as fb
from archive import RAW, ROOT, RUNS, get, sha, utc, write_json

DATA = ROOT / "station"
DATA.mkdir(exist_ok=True)
DB = DATA / "index.db"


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
    sources = {p.name: sha(p) for p in files}
    dest = DATA / "versions" / fb.identity(sources)
    dest.mkdir(parents=True, exist_ok=True)
    for path in files:
        if not (dest / path.name).exists():
            (dest / path.name).write_bytes(path.read_bytes())
        if sha(dest / path.name) != sources[path.name]:
            raise ValueError("changed source")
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
