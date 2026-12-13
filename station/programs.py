"""Persistent observing programmes and target metadata. Immutable science records live separately."""

from common import DATA, ROOT, RAW, fb, connect, get, json, sha, time, utc, write_json
from archive import MSTARS
import csv
from collections import defaultdict
from astropy.io import fits
import numpy as np

PLANETS = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+kepid,kepoi_name,kepler_name,koi_disposition,koi_period,koi_time0bk,koi_duration,koi_depth,koi_srad,koi_steff,ra,dec+from+cumulative&format=csv"
# Stellar profiles and search priorities are independent dimensions.
WEIGHTS = {"hidden": 15, "red": 10, "deep": 0, "long": 10, "watch": 0}
ALLOCATION = {"outside": 30, "gap": 20, "hidden": 15, "red": 10, "long": 10, "ztf": 15}
WHEEL = "outside gap hidden red outside long gap outside hidden outside gap long outside red hidden gap outside".split()


def init(c):
    c.executescript("""
    CREATE TABLE IF NOT EXISTS stars(
      kic TEXT PRIMARY KEY, ra REAL, dec REAL, mag REAL, crowd REAL, psf REAL, quarters INTEGER,
      program TEXT, planets TEXT, confirmed INTEGER, red INTEGER, priority REAL);
    CREATE INDEX IF NOT EXISTS members ON stars(program,priority DESC);
    CREATE TABLE IF NOT EXISTS profiles(kic TEXT PRIMARY KEY, stamp TEXT, digest TEXT, payload TEXT,
      program TEXT, rarities INTEGER, sensitivity REAL, timing REAL);
    CREATE TABLE IF NOT EXISTS watchlist(kic TEXT PRIMARY KEY, reason TEXT, added TEXT, next REAL, last TEXT, error TEXT,
      attempts INTEGER DEFAULT 0, urgent INTEGER DEFAULT 0);
    CREATE INDEX IF NOT EXISTS nextwatch ON watchlist(next);
    CREATE TABLE IF NOT EXISTS visits(kic TEXT PRIMARY KEY,digest TEXT, stamp TEXT, sectors INTEGER,
      points INTEGER, snr REAL, ephemeris TEXT);
    CREATE TABLE IF NOT EXISTS news(id TEXT PRIMARY KEY, kic TEXT, stamp TEXT, message TEXT, category TEXT);
    CREATE TABLE IF NOT EXISTS program_runs(kic TEXT PRIMARY KEY,program TEXT, stamp TEXT, seconds REAL, digest TEXT);
    DROP VIEW IF EXISTS alternates;
    CREATE VIEW alternates AS
    SELECT t.id,json_extract(t.summary,'$.best.period') period,json_extract(t.summary,'$.holdout.snr') score
    FROM checks t JOIN records r ON t.id=r.id JOIN stars s ON s.kic=substr(r.name,5)
    WHERE t.kind='gpu' AND json_extract(t.summary,'$.lead')=1 AND NOT EXISTS (
        SELECT 1 FROM checks g WHERE g.id=t.id AND g.kind='shape_gpu' AND json_array_length(g.summary,'$.flags')>0
    ) AND NOT EXISTS (
        SELECT 1 FROM json_each(s.planets) p, (SELECT 1.0 AS ratio UNION ALL SELECT 0.5 UNION ALL SELECT 2
            UNION ALL SELECT 3 UNION ALL SELECT 1.0/3 UNION ALL SELECT 4 UNION ALL SELECT 0.25) h
        WHERE abs(json_extract(t.summary,'$.best.period')/json_extract(p.value,'$.period')/h.ratio-1)<0.002
    );
    CREATE INDEX IF NOT EXISTS ran ON program_runs(stamp);
    CREATE TABLE IF NOT EXISTS dip_epochs(kic TEXT, day REAL, PRIMARY KEY(kic,day));
    CREATE INDEX IF NOT EXISTS dip_day ON dip_epochs(day);
    """)
    if "program" not in [r[1] for r in c.execute("PRAGMA table_info(jobs)")]:
        c.execute("ALTER TABLE jobs ADD COLUMN program TEXT")
    c.execute(
        "CREATE INDEX IF NOT EXISTS byprogram ON jobs(lane,program,rank DESC) WHERE finished IS NULL"
    )
    c.commit()


def watch(c, k, reason, priority=0):
    c.execute(
        """INSERT INTO watchlist(kic,reason,added,next,urgent) VALUES(?,?,?,?,?)
    ON CONFLICT(kic) DO UPDATE SET reason=excluded.reason, urgent=excluded.urgent,next=0
    WHERE excluded.urgent>watchlist.urgent AND excluded.reason!=watchlist.reason""",
        (str(k), reason, utc(), 0, priority),
    )


def notify(c, k, category, text, key):
    c.execute(
        "INSERT OR IGNORE INTO news VALUES(?,?,?,?,?)",
        (key, str(k), utc(), text, category),
    )


def seed(c):
    init(c)
    if c.execute("select 1 from stars limit 1").fetchone():
        return
    cat = ROOT / "selection/source.fits"
    m = get(MSTARS)
    ko = get(PLANETS, "csv")
    planets = defaultdict(list)
    with (RAW / ko["sha256"]).open() as f:
        for row in csv.DictReader(f):
            if row["koi_disposition"] not in ("CANDIDATE", "CONFIRMED"):
                continue
            if not all(row["koi_" + col] for col in ("period", "time0bk", "duration")):
                continue
            k = int(row["kepid"])
            planets[k].append(
                dict(
                    name=row["kepler_name"] or row["kepoi_name"],
                    koi=row["kepoi_name"],
                    period=float(row["koi_period"]),
                    epoch=float(row["koi_time0bk"]),
                    hours=float(row["koi_duration"]),
                    ppm=float(row["koi_depth"] or 0),
                    status=row["koi_disposition"],
                    radius=float(row["koi_srad"] or 0),
                    temperature=float(row["koi_steff"] or 0),
                )
            )
    if len(planets) < 2000:
        raise ValueError("incomplete KOI archive")
    ms = set(map(int, fits.getdata(RAW / m["sha256"])["kic"]))
    jobs = {
        int(k): v for k, v in c.execute("select key,rank from jobs where lane='kepler'")
    }

    def number(x):
        return round(float(x), 5) if np.isfinite(x) else None

    rows = {}
    with fits.open(cat) as h:
        d = h[1].data
        arr = [
            np.asarray(d[n])
            for n in (
                "kic",
                "ra",
                "dec",
                "phot_g_mean_mag",
                "crowdsap",
                "psffrac",
                "psf_avail",
            )
        ]
        for i, (k, a, b, g, r, p, pattern) in enumerate(zip(*arr)):
            k = int(k)
            if k not in jobs:
                continue
            mag, crowd, psf = map(number, (g, r, p))
            red = k in ms
            q = pattern.count("1")
            n = sum(s["status"] == "CONFIRMED" for s in planets.get(k, []))
            # Prefer measured coverage and isolation. G is an optical magnitude, not a distance.
            rank = (
                q
                + 3 * min(crowd or 0, 1)
                + 3 * min(psf or 0, 1)
                - 0.5 * max((mag or 21) - 11, 0)
            )
            if n:
                rank += 30 * (n >= 2) + min(n, 8) - 70
            if k in rows and rows[k][-1] > rank:
                continue
            rows[k] = [
                str(k),
                float(a),
                float(b),
                mag,
                crowd,
                psf,
                q,
                "hidden" if n else "deep",
                json.dumps(planets.get(k, [])),
                n,
                int(red),
                round(rank, 4),
            ]
    reds = sorted(
        (r for r in rows.values() if r[10] and not r[9] and r[6] >= 8),
        key=lambda x: -x[-1],
    )[:5000]
    for r in reds:
        r[7] = "red"
    # A high-coverage, deterministic sample distributed across the field.
    for k, r in rows.items():
        if r[7] == "deep" and r[6] >= 12 and k % 5 in (0, 1):
            r[7] = "long"
    meta = dict(koi=ko, mstars=m, source=sha(cat), created=utc(), weights=WEIGHTS)
    write_json(DATA / "programs.json", meta)
    with c:
        c.executemany(
            "insert into stars values(?,?,?,?,?,?,?,?,?,?,?,?)", rows.values()
        )
        c.executemany(
            "update jobs set program=?,rank=case when ? in ('hidden','red','long') then ? else rank end where lane='kepler' and key=?",
            ((r[7], r[7], r[-1], r[0]) for r in rows.values()),
        )
        c.execute(
            "update jobs set program='deep' where lane='kepler' and program is null"
        )
        c.execute(
            """INSERT OR IGNORE INTO watchlist(kic,reason,added,next,urgent)
          SELECT kic,case when confirmed>=2 then 'Multi-planet system' when program='red' then 'M dwarf' else 'Planet host' end,?,0,
          case when confirmed>=2 then 4 when program='red' then 2 else 1 end from stars where program in ('hidden','red')""",
            (utc(),),
        )
        for k in fb.CONTROL:
            watch(c, k, "Reference", 20)
        for (name,) in c.execute(
            "SELECT name FROM records WHERE review=1 AND source='kepler'"
        ):
            watch(c, name.split()[1], "Signal for review", 100)
        watch(c, 3239945, "Long-period reference", 12)
        print("Selected", len(rows), len(reds), flush=True)


def pick(c, excluded):
    v = c.execute("select version from surveys order by rowid desc limit 1").fetchone()
    if not v:
        return None
    row = c.execute("select pos from cursor where lane='coverage'").fetchone()
    pos = row[0] if row else 0
    group = WHEEL[pos % len(WHEEL)]
    # Alternate substitution between the two novelty strata.
    if pos % 34 in (16, 32):
        group = "comparison"
    for bucket in dict.fromkeys(
        (
            "focus",
            group,
            # Preserve the clean tier and the comparison sample. Refill a
            # depleted programme before falling back to general deep fields.
            *([group + "2"] if group in ("gap", "outside") else []),
            "gap",
            "outside",
            "gap2",
            "outside2",
            "deep",
            "red",
            "long",
            "hidden",
            "comparison",
        )
    ):
        if bucket == "focus":
            items = c.execute(
                "select key,attempts from jobs where lane='kepler' and finished is null and rank>=9999 and due<=? order by rank desc",
                (time.time(),),
            )
        else:
            items = c.execute(
                """select j.key,j.attempts from coverage a indexed by pool cross join jobs j
                on j.lane='kepler' and j.key=a.kic where a.bucket=? and j.finished is null
                and j.due<=? order by a.weight desc limit ?""",
                (bucket, time.time(), len(excluded) + 1),
            )
        job = next((tuple(r) for r in items if r[0] not in excluded), None)
        # A live SELECT cursor pins a WAL snapshot. Release it before taking
        # the writer lock, or a concurrent screen commit can cause SQLITE_BUSY_SNAPSHOT.
        items.close()
        if job:
            with c:
                c.execute("BEGIN IMMEDIATE")
                if not c.execute(
                    "select 1 from jobs where key=? and lane='kepler' and finished is null and due<=?",
                    (job[0], time.time()),
                ).fetchone():
                    continue
                c.execute(
                    "insert or ignore into dispatch values(?,?,?,?)",
                    (job[0], bucket, utc(), v[0]),
                )
                if bucket != "focus":
                    c.execute(
                        "insert or replace into cursor values('coverage',?)", (pos + 1,)
                    )
            return job
    return None


def triage(c, k, summary):
    # Keep the original screen intact. Apply population checks to the derived profile only.
    result = dict(summary)
    events = result.get("events", [])
    c.executemany(
        "INSERT OR IGNORE INTO dip_epochs VALUES(?,?)",
        ((str(k), e["day"]) for e in events),
    )
    if not result.get("flag"):
        return result
    label = result.pop("flag")
    # Compare to at most 256 recent stars, not an ever-growing number of opportunities.
    epochs = c.execute(
        """select day from dip_epochs where kic in
        (select kic from profiles where rarities>0 and kic!=? order by rowid desc limit 256)""",
        (str(k),),
    ).fetchall()
    times = np.sort([v[0] for v in epochs])
    coincident = []
    usable = []
    for e in events:
        x = e["day"]
        lo, hi = np.searchsorted(times, [x - 0.22, x + 0.22])
        # At most one peak per 1.2 days per star.
        if hi - lo >= max(3, len(times) * 0.003):
            coincident.append(x)
        elif e["aperture"] and e["snr"] >= 10 and e["depth"] < 30000:
            usable.append(e)
    result["shared_epochs"] = coincident
    dates = {e["day"] for e in usable}
    pairs = [p for p in result["pairs"] if {p["first"], p["second"]} <= dates]
    result["review_pairs"] = pairs
    if len(events) > 6:
        result["caution"] = "Frequent dips. Inspect variability before follow-up."
    elif not usable or max(e["snr"] for e in usable) < 12:
        result["caution"] = (
            "No sufficiently strong isolated event after checking other stars."
        )
    elif pairs:
        result["flag"] = "Possible pair"
    elif label == "Isolated dip" and len(usable) == 1:
        result["flag"] = label
    elif (
        len(usable) >= 2
        and max(e["snr"] for e in usable) >= 15
        and max(dates) - min(dates) > 3
    ):
        result["flag"] = "Irregular dips"
    else:
        result["caution"] = "Event pattern needs inspection before follow-up."
    return result


def profile(c, k, summary, id, stamp, group):
    summary = triage(c, k, summary)
    events = summary.get("events", [])
    n = len(events)
    timing = summary.get("timing") or {}
    c.execute(
        "INSERT OR REPLACE INTO profiles VALUES(?,?,?,?,?,?,?,?)",
        (
            str(k),
            stamp,
            id,
            json.dumps(summary, allow_nan=False),
            group,
            n,
            summary.get("limit"),
            timing.get("scatter_min"),
        ),
    )
    if summary.get("extended"):
        notify(
            c,
            k,
            "Extended period",
            "Repeated dips passed early and later checks",
            id + "-period",
        )
        watch(c, k, "Extended period", 65)
    if summary.get("flag"):
        notify(
            c,
            k,
            "Isolated transit",
            summary["flag"] + " · compare against raw aperture and neighbors",
            id,
        )
        watch(c, k, summary["flag"], 45)


if __name__ == "__main__":
    seed(connect())
