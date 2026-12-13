"""Versioned public cross-match. Publish only a complete generation."""

import csv, hashlib, math, sys, traceback
from urllib.parse import urlencode
from common import DATA, RAW, ROOT, connect, get, sha, utc, time, json, write_json
from archive import KOI, TCE
from pathlib import Path
from astropy.io import fits
from scipy.spatial import cKDTree
import numpy as np

HOURS = "01p5 02p0 02p5 03p0 03p5 04p5 05p0 06p0 07p5 09p0 10p5 12p0 12p5 15p0".split()
EB = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/151/68/catalog&-out.max=unlimited"


def tap(query):
    return "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
        dict(query=query, format="csv")
    )


DR = tap(
    "select kepid,timeoutsumry,st_quarters,mass,radius,dataspan,dutycycle,ra,dec,"
    + ",".join(
        field + d for field in ("timeout", "mesthres", "rrmscdpp") for d in HOURS
    )
    + " from keplerstellar where st_delivname='q1_q17_dr25_stellar'"
)
URLS = dict(
    dr25=DR,
    koi=KOI,
    tce=TCE,
    toi=tap("select tid,toi,ra,dec,pl_orbper from toi"),
    planet=tap("select hostname,pl_name,ra,dec,pl_orbper from pscomppars"),
    eb=EB,
)


def init(c):
    c.executescript("""
 CREATE TABLE IF NOT EXISTS surveys(version TEXT PRIMARY KEY, stamp TEXT, doc TEXT);
 CREATE TABLE IF NOT EXISTS coverage(kic TEXT PRIMARY KEY, gaia TEXT, quarters TEXT, dr TEXT, gap INTEGER, links TEXT, bucket TEXT, weight REAL, details TEXT);
 CREATE INDEX IF NOT EXISTS pool ON coverage(bucket, weight desc);
 CREATE TABLE IF NOT EXISTS dispatch(kic TEXT PRIMARY KEY,bucket TEXT, stamp TEXT, version TEXT);
 CREATE TABLE IF NOT EXISTS trials(kic TEXT,kind TEXT,seed INTEGER,stamp TEXT,score REAL,passed INTEGER,recovered INTEGER,doc TEXT,PRIMARY KEY(kic,kind,seed));
 CREATE TABLE IF NOT EXISTS statistics(id TEXT PRIMARY KEY,kic TEXT,stamp TEXT,doc TEXT);
 CREATE TABLE IF NOT EXISTS predictions(id TEXT PRIMARY KEY,kic TEXT,stamp TEXT,doc TEXT);
 CREATE INDEX IF NOT EXISTS predict_star ON predictions(kic,stamp);
 CREATE TABLE IF NOT EXISTS outcomes(id TEXT,visit TEXT,stamp TEXT,doc TEXT,PRIMARY KEY(id,visit));
 CREATE TABLE IF NOT EXISTS observations(id TEXT PRIMARY KEY,plan TEXT,stamp TEXT,doc TEXT);
 CREATE TABLE IF NOT EXISTS partial_stacks(key text primary key,digest text,frames integer,requested integer,tracks integer);
 CREATE TABLE IF NOT EXISTS stacks(id TEXT PRIMARY KEY, stamp TEXT, doc TEXT);
 CREATE TABLE IF NOT EXISTS enrich(kic TEXT PRIMARY KEY,stamp TEXT,doc TEXT);
 """)


def vec(pos):
    ra, dec = np.radians(np.asarray(pos, dtype=float)).T
    return np.column_stack(
        (np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec))
    )


def num(x):
    return float(x) if x and math.isfinite(float(x)) else None


def inputs(refresh):
    files = {}
    for name, url in URLS.items():
        print("Retrieving", name, flush=True)
        files[name] = get(
            url, "csv" if name in ("koi", "tce") else "text", refresh=refresh
        )
    return files


def rows(files, n):
    with (RAW / files[n]["sha256"]).open() as f:
        if n == "eb":
            reader = csv.DictReader(
                (line for line in f if line.strip() and not line.startswith("#")),
                delimiter="\t",
            )
            next(reader)
            next(reader)
        else:
            reader = csv.DictReader(f)
        yield from reader


def catalog(files):
    # KIC identifiers survive coordinate differences. Pair the published binary list
    # with the SIMBAD positions supplied by VizieR, keeping ID-only matches.
    entries = []
    ids = {}
    counts = {}
    for n, key, p, minimum in [
        ("koi", "kepoi_name", "koi_period", 9000),
        ("tce", "tce_plnt_num", "tce_period", 30000),
        ("toi", "toi", "pl_orbper", 5000),
        ("planet", "pl_name", "pl_orbper", 5000),
        ("eb", "KIC", "Per", 2500),
    ]:
        count = 0
        for r in rows(files, n):
            k = str(int(r["KIC"])) if n == "eb" else r.get("kepid")
            label = r[key].strip()
            if n == "tce":
                label = k + "." + label
            item = dict(source=n, label=label, period=num(r[p].strip()))
            if n == "toi":
                item["tic"] = r["tid"]
            if n == "koi":
                item["disposition"] = r["koi_disposition"]
            if k:
                ids.setdefault(k, []).append(item)
            pos = tuple(
                num(r[col].strip())
                for col in (("_RA", "_DE") if n == "eb" else ("ra", "dec"))
            )
            if None not in pos:
                entries.append((pos, item, k))
            count += 1
        if count < minimum:
            raise ValueError((n, count))
        counts[n] = count
    return entries, ids, counts


def wider_cohort(q, crowd, psf, mag, links, gap, dr):
    if (not links and q >= 12 and (crowd or 0) >= 0.75
            and (psf or 0) >= 0.4 and 0 < (mag or 0) <= 17):
        if dr == "outside":
            return "outside2"
        if gap:
            return "gap2"


def defer_low_psf(k, psf):
    # Preserve a fixed, outcome-independent 10% sample at its original weight.
    if psf is None or psf >= 0.20:
        return False
    return int.from_bytes(hashlib.sha256(("psf-v1/" + str(k)).encode()).digest()[:8], "big") % 10 != 0


def build(c, refresh):
    files = inputs(refresh)
    entries, ids, counts = catalog(files)
    reports = Path(__file__).with_name("reports.json")
    refs = json.loads(reports.read_text())
    for ref in refs:
        k = ref["kic"]
        pos = c.execute("select ra,dec from stars where kic=?", (k,)).fetchone()
        record = dict(source="report", **ref)
        if pos:
            entries.append((tuple(pos), record, k))
        ids.setdefault(k, []).append(record)
    counts["reports"] = len(refs)
    tree = cKDTree(vec([v[0] for v in entries]))
    stars = c.execute(
        "select kic,ra,dec,quarters,crowd,psf,mag,program,priority from stars"
    ).fetchall()
    sky = vec([(s[1], s[2]) for s in stars])
    nearby = tree.query_ball_point(sky, 2 * math.sin(math.radians(1 / 60) / 2))
    src = ROOT / "selection/source.fits"
    source = {}
    with fits.open(src) as h:
        d = h[1].data
        for k, a, b, g, t in zip(
            *(
                np.asarray(d[n])
                for n in ("kic", "ra", "dec", "gaia_designation", "psf_avail")
            )
        ):
            if k > 0:
                source[str(int(k)), float(a), float(b)] = (str(g), str(t))
    print("Reading stellar flags", flush=True)
    flags = {}
    for r in rows(files, "dr25"):
        key = r["kepid"]
        flag = r["timeoutsumry"]
        codes = "".join(r["timeout" + h] or "?" for h in HOURS)
        if flag not in ("1", "0", "") or len(codes) != 14 or set(codes) - set("012?"):
            raise ValueError((flag, codes))
        details = dict(
            codes=codes,
            threshold=[num(r["mesthres" + h]) for h in HOURS],
            cdpp=[num(r["rrmscdpp" + h]) for h in HOURS],
            quarters=r["st_quarters"],
            mass=num(r["mass"]),
            radius=num(r["radius"]),
            days=num(r["dataspan"]),
            duty=num(r["dutycycle"]),
        )
        flags[key] = (
            {"1": "complete", "0": "partial", "": "unknown"}[flag],
            int(flag == "0" and bool(set(codes[:8]) & set("12"))),
            json.dumps(details, separators=(",", ":")),
        )
    if len(flags) != 200038:
        raise ValueError("incomplete DR25 release")
    c.execute("drop table if exists temp.stage")
    c.execute("create temp table stage as select * from coverage where 0")

    def generate():
        for i, (k, a, b, q, crowd, psf, g, program, score) in enumerate(stars):
            dr, gap, details = flags.get(k, ("outside", 0, "{}"))
            links = []
            found = set()
            for j in nearby[i]:
                _, item, host = entries[j]
                distance = (
                    math.degrees(
                        2 * math.asin(np.linalg.norm(tree.data[j] - sky[i]) / 2)
                    )
                    * 3600
                )
                links.append(dict(item, arcsec=round(distance, 3), same=k == host))
                found.add(id(item))
            links.sort(key=lambda r: r["arcsec"])
            links.extend(
                dict(item, arcsec=None, same=True)
                for item in ids.get(k, [])
                if id(item) not in found
            )
            gaia, mask = source.get((k, a, b), (None, None))
            quality = (
                q >= 12
                and (crowd or 0) >= 0.85
                and (psf or 0) >= 0.6
                and (g or 99) <= 16
            )
            if quality and not links and (gap or dr == "outside"):
                bucket = "outside" if dr == "outside" else "gap"
            elif program == "hidden":
                bucket = "hidden"
            elif wider := wider_cohort(q, crowd, psf, g, links, gap, dr):
                bucket = wider
            elif (
                quality
                and not links
                and dr == "complete"
                and int(k) * 2654435761 % 100 < 10
            ):
                bucket = "comparison"
                score = (int(k) * 2654435761) % 4294967296
            elif program in ("red", "long"):
                bucket = program
            else:
                bucket = "deep"
                score += int(not links) * 20 + int(dr != "complete") * 10
            if bucket in ("deep", "red") and defer_low_psf(k, psf):
                score -= 12
            yield (
                k,
                gaia,
                mask,
                dr,
                gap,
                json.dumps(links, separators=(",", ":")),
                bucket,
                score,
                details,
            )

    with c:
        c.executemany("insert into stage values (?,?,?,?,?,?,?,?,?)", generate())
        if c.execute("select count(*) from stage where gaia is not null").fetchone()[
            0
        ] < 0.99 * len(stars):
            raise ValueError("source identity mismatch")
        from common import atomic_write, fb

        path = Path(__file__)
        source_dir = DATA / "versions" / sha(path)
        source_dir.mkdir(exist_ok=True, parents=True)
        target = source_dir / "survey.py"
        if not target.exists():
            atomic_write(target, path.read_bytes())
        meta = dict(
            inputs=files,
            reports=refs,
            reports_sha256=sha(reports),
            source=sha(src),
            code=sha(Path(__file__)),
            counts=counts,
            stars=len(stars),
            stamp=utc(),
            hours=[float(x.replace("p", ".")) for x in HOURS],
        )

        version = fb.identity(meta)
        write_json(DATA / (version + ".json"), meta)
        c.execute("delete from coverage")
        c.execute("insert into coverage select * from stage")
        c.execute(
            "insert into surveys values(?,?,?)",
            (version, meta["stamp"], json.dumps(meta)),
        )
    c.execute("drop table stage")
    print("Published", version, counts, flush=True)


if __name__ == "__main__":
    import fcntl

    c = connect()
    init(c)
    if "init" in sys.argv:
        sys.exit()
    lock = (DATA / "survey.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    if "once" in sys.argv:
        build(c, False)
        sys.exit()
    while True:
        try:
            stamp = c.execute("select max(unixepoch(stamp)) from surveys").fetchone()[0]
            if not stamp or time.time() - stamp > 7 * 86400:
                build(c, bool(stamp))
            time.sleep(3600)
        except Exception:
            traceback.print_exc()
            time.sleep(1800)
