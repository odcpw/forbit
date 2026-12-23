"""Private evidence packets, review routes and offline work exchange. No send path."""

import io
import json
import re
import shutil
import sys
import time
import zipfile
from functools import lru_cache
from pathlib import Path

import expert
import investigate
import replication
import orbit_worker
import shortlist
from common import DATA, HERE, connect, fb, sha, utc, write_json

LAB = DATA / "lab"
ROUTES = {
    "Kepler": (
        "Transit specialist",
        "Independent photometry, pixel localization and binary alternatives",
        None,
    ),
    "TESS": (
        "TESS follow-up / ExoFOP",
        "TIC identity, prior TOI and binary searches, centroid and independent sector",
        "https://exofop.ipac.caltech.edu/tess/candidate_help.php",
    ),
    "Motion": (
        "Astrometry specialist / Minor Planet Center",
        "Multi-night linkage, MPC identification and astrometry review",
        "https://docs.minorplanetcenter.net/mpc-ops-docs/astrometry/reporting-observations/",
    ),
    "Infrared": (
        "Infrared photometrist",
        "Independent W3 images, background motion, stellar SED and dust tests",
        None,
    ),
    "Fading": (
        "Variable-star specialist / AAVSO VSX",
        "Independent light curve, VSX, blending and image checks",
        "https://www.aavso.org/vsx/",
    ),
    "Companions": (
        "Binary-star spectroscopist",
        "Independent radial velocities, luminous companion, triple and alias tests",
        None,
    ),
    "Controls": ("Methods review only", "Previously reported comparison object", None),
}


def init(c):
    LAB.mkdir(exist_ok=True)
    shortlist.init(c)
    expert.init(c)
    replication.init(c)
    c.executescript("""
    CREATE TABLE IF NOT EXISTS lab_feed(
      lane TEXT PRIMARY KEY, cursor INTEGER DEFAULT 0, examined INTEGER DEFAULT 0,
      stamp TEXT, next REAL DEFAULT 0, failure TEXT, failures INTEGER DEFAULT 0);
    CREATE TABLE IF NOT EXISTS lab_queue(
      lane TEXT, target TEXT, rank REAL, payload TEXT, due REAL DEFAULT 0,
      attempts INTEGER DEFAULT 0, failure TEXT, PRIMARY KEY(lane,target));
    CREATE INDEX IF NOT EXISTS lab_due ON lab_queue(lane,due);
    CREATE TABLE IF NOT EXISTS lab_result(
      lane TEXT, target TEXT, stamp TEXT, state TEXT, summary TEXT,
      digest TEXT UNIQUE, task TEXT, PRIMARY KEY(lane,target));
    CREATE INDEX IF NOT EXISTS lab_updated ON lab_result(lane,stamp);
    CREATE TABLE IF NOT EXISTS lab_returns(task TEXT PRIMARY KEY, stamp TEXT, checksum TEXT);
    """)


@lru_cache(maxsize=1)
def source_hashes():
    hashes = {
        k: sha(HERE / k)
        for k in (
            "lab.py",
            "lab_review.py",
            "anomalies.py",
            "gaia_epochs.py",
            "companion_review.py",
            "companion_field.py",
            "orbit_worker.py",
            "transit_check.py",
            "metrics.py",
            "vetting.py",
            "shortlist.py",
            "field_catalogue.py",
            "survey.py",
            "morphology.py",
            "science.py",
            "reports.json",
            "figure.py",
            "expert.py",
            "models.py",
            "replication.py",
            "infrared.py",
            "investigate.py",
            "elg.json",
        )
    }

    folder = DATA / "versions" / fb.identity(hashes)
    folder.mkdir(parents=True, exist_ok=True)
    for name, digest in hashes.items():
        dst = folder / name
        if not dst.is_file():
            shutil.copyfile(HERE / name, dst)
        if sha(dst) != digest:
            raise ValueError("Lab source changed")
    return hashes


def save(c, lane, target, state, summary, evidence, refs, unit=None):
    contact, requirements, guide = ROUTES[lane]
    holds = [
        requirements,
        "Check literature, aliases, attribution and release rights",
        "Human scientific review and explicit release approval",
    ]
    holds[:0] = evidence.get("blockers", [])
    if state != "review":
        holds.insert(0, "Ineligible for submission")
    doc = dict(
        program=lane,
        target=target,
        disposition=state,
        summary=summary,
        review=dict(channel=contact, guide=guide, holds=holds, transmission="disabled"),
        evidence=evidence,
        inputs=refs,
        dependencies=fb.versions(),
        software=source_hashes(),
    )
    task = None
    if unit:
        task = orbit_worker.digest(unit)
        if doc["evidence"]["solution"]["task"] != task:
            raise ValueError("Task mismatch")
        write_json(LAB / (task + ".task"), unit)
    key = fb.identity(doc)
    # Serialize Kepler publication with historical revision compaction.
    if lane == "Kepler" and not c.in_transaction:
        c.execute("begin immediate")
    if not (LAB / (key + ".json")).is_file():
        write_json(LAB / (key + ".json"), doc)
    else:
        fb.read(LAB / (key + ".json"))
    c.execute(
        """insert into lab_result values(?,?,?,?,?,?,?)
        on conflict(lane,target) do update set stamp=excluded.stamp,state=excluded.state,
        summary=excluded.summary,digest=excluded.digest,task=excluded.task
        where digest<>excluded.digest""",
        (lane, target, utc(), state, summary, key, task),
    )


def packet(c, key):
    if (
        not re.fullmatch("[a-f0-9]{64}", key)
        or not c.execute("select 1 from lab_result where digest=?", (key,)).fetchone()
    ):
        raise ValueError("Unknown review")
    return fb.read(LAB / (key + ".json"))


def task_for(c, key):
    doc = packet(c, key)
    task = doc["evidence"]["solution"]["task"]
    unit = json.loads((LAB / (task + ".task")).read_bytes())
    if (
        task != orbit_worker.digest(unit)
        or sha(HERE / "orbit_worker.py") != doc["software"]["orbit_worker.py"]
    ):
        raise ValueError("Worker or task changed")
    return unit


def benchmark_kit():
    """Positive file list. Never package station state, paths or operator files."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for name in investigate.FILES:
            z.writestr(name, (HERE / "benchmark" / name).read_bytes())
        result = investigate.lookup("benchmark", {})
        if result:
            z.writestr("results.json", json.dumps(result, indent=2, allow_nan=False))
    return buf.getvalue()


def kit(c, key):
    unit = task_for(c, key)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.write(HERE / "orbit_worker.py", "orbit_worker.py")
        z.writestr("task.json", json.dumps(unit, allow_nan=False))
        z.writestr(
            "README.txt",
            f"""fOrbit | Offline Gaia orbit check
This pilot uses public ESA Gaia / DPAC along-scan measurements.
Gaia DR4 {unit["source"]}   Task SHA-256 {orbit_worker.digest(unit)}
The columns are days relative to J2017.5, scan angle in degrees, parallax
factor, along-scan position in mas and uncertainty in mas, per transit.
Use a local Python 3.11+ environment with NumPy and SciPy installed.
Review the code and run one task with
    python orbit_worker.py task.json > result.json
Return only result.json to the organizer. No upload or polling is built in.
This is a numerical reproducibility check. It cannot confirm a discovery.
""",
        )
    return buf.getvalue()


def accept(c, path):
    if path.stat().st_size > 8192:
        raise ValueError("Oversize result")
    report = json.loads(path.read_bytes())
    if not isinstance(report, dict) or not isinstance(report.get("task"), str):
        raise TypeError("Missing task")
    key = report["task"]
    row = c.execute("select digest from lab_result where task=?", (key,)).fetchone()
    if not row:
        raise ValueError("Unissued task")
    expected = orbit_worker.solve(task_for(c, row[0]))
    if orbit_worker.digest(expected) != orbit_worker.digest(report):
        raise ValueError("Different numerical result, hold for manual inspection")
    with c:
        changed = c.execute(
            "insert or ignore into lab_returns values(?,?,?)",
            (key, utc(), orbit_worker.digest(report)),
        ).rowcount
    print("Reproduced" if changed else "Already checked", key)


@lru_cache(maxsize=256)
def kepler_status(key):
    item = fb.read(LAB / (key + ".json"))
    f = item["evidence"].get("prefilter") or {}
    return (
        f.get("status"),
        len(f.get("holds", [])),
        min((v["expires"] for v in f.get("records", {}).values()), default=0),
    )


def summary(c):
    feeds = [
        dict(r)
        for r in c.execute("""select f.*, (select count(*) from lab_queue q where
        q.lane=f.lane) as pending, (select count(*) from lab_queue q where q.lane=f.lane
        and q.attempts>0) as retry, (select failure from lab_queue q where q.lane=f.lane and
        q.failure is not null order by q.due desc limit 1) as problem from lab_feed f""")
    ]
    for f in feeds:
        f["cursor"] = str(f["cursor"])
    beat = LAB / "heartbeat"
    now = time.time()
    rolling = dict(
        c.execute(
            """select count(*) processed, coalesce(sum(trials>0),0) screened,
        coalesce(sum(trials>0 and stamp>=?),0) recent,
        coalesce(sum(promoted and not audit),0) promoted,
        coalesce(sum(trials),0) trials,min(stamp) oldest,max(stamp) newest
        from screens where stamp>=?""",
            (utc(now - 3600), utc(now - 86400)),
        ).fetchone()
    )
    rolling["fields"] = c.execute(
        "select count(*) from records where source='ztf' and stamp>=?",
        (utc(now - 86400),),
    ).fetchone()[0]
    rolling["alerts"] = c.execute(
        "select count(*) from fresh_alerts where received>=?", (utc(now - 86400),)
    ).fetchone()[0]
    pending = [
        dict(r)
        for r in c.execute("""select target, attempts, failure,
        json_extract(payload,'$.row.period') as period from lab_queue
        where lane='Companions' order by rank desc limit 12""")
    ]
    reports = {}
    for name in ROUTES:
        reports[name] = [
            dict(r)
            for r in c.execute(
                """select target,stamp,state,summary,digest,task
            from lab_result where lane=? order by (state='review') desc,
            (summary like 'Deep check%' or summary like 'Gaia register%') desc,
            (state='queued') desc,
            (summary='W3 image reviewed') desc,stamp desc,target limit 40""",
                (name,),
            )
        ]
    # Keep the operator's recipient and correspondence off the web service.
    for row in reports["Kepler"]:
        status, count, expires = kepler_status(row["digest"])
        row["screen"] = status if expires > now else "Pending checks"
        row["cautions"] = count
    reports["Kepler"].sort(
        key=lambda r: (
            r["state"] != "review",
            r["screen"] != "Internal shortlist",
            r["cautions"],
        )
    )
    benchmark = investigate.lookup("benchmark", {})
    return dict(
        benchmark={k: v["summary"] for k, v in benchmark["result"].items()}
        if benchmark
        else None,
        expert=dict(
            internal=c.execute(
                "select count(*) from lab_result where state='review'"
            ).fetchone()[0],
            approved=c.execute(
                "select count(*) from expert_log where action='approved'"
            ).fetchone()[0],
            contacted=c.execute(
                "select count(*) from expert_log where action='contacted'"
            ).fetchone()[0],
            checks={
                lane: items + expert.COMMON for lane, items in expert.CHECKS.items()
            },
        ),
        feeds=feeds,
        reports=reports,
        pending=pending,
        last_review=utc(beat.stat().st_mtime) if beat.is_file() else None,
        registry=json.loads((HERE / "elg.json").read_bytes()),
        rolling=rolling,
        stamp=utc(),
        sent=False,
        returns=c.execute("select count(*) from lab_returns").fetchone()[0],
        counts=[
            dict(r)
            for r in c.execute(
                "select lane,state,count(*) n from lab_result group by lane,state"
            )
        ],
    )


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "init":
        with connect() as c:
            init(c)
    elif len(sys.argv) == 3 and sys.argv[1] == "accept":
        accept(connect(), Path(sys.argv[2]))
    else:
        sys.exit("Run lab_review.py init | lab_review.py accept result.json")
