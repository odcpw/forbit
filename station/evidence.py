"""Independent, read-only reductions plus pre-registered future timing tests."""

import csv, json, math, sys, traceback, time, hashlib
from pathlib import Path
from datetime import datetime
from urllib.parse import urlencode
from astropy.time import Time
from astropy.io import fits
import numpy as np
from common import DATA, HERE, RAW, archive_sources, fb, sha, connect, utc, write_json
import transit, science, observatory


def sigma(fit, cov, n):
    if not cov:
        return None
    v = cov["epoch_var"] + n * n * cov["period_var"] + 2 * n * cov["cross"]
    return round(math.hypot(math.sqrt(max(0, v)) * 1440, fit["scatter_min"] or 0), 2)


def register(c, info, curve):
    k = str(info["kic"])
    key = fb.identity(dict(curve=curve["sha256"], ref=info["reference"]))
    for row in c.execute(
        "select id,doc from predictions where kic=? order by stamp desc", (k,)
    ):
        prev = json.loads(row["doc"])
        if (
            prev["key"] == key
            and time.time() - datetime.fromisoformat(prev["created"]).timestamp()
            < 45 * 86400
        ):
            return row["id"]
    path = RAW / curve["sha256"]
    if sha(path) != curve["sha256"]:
        raise ValueError("Curve changed")
    with fits.open(path) as h:
        if h[0].header["KEPLERID"] != int(k):
            raise ValueError("Incorrect KIC")
        a = transit.series(h[1].data, "observed")
    cov = {}
    fit = science.timefit(a, info["reference"], uncertainty=cov)
    if not fit:
        return
    stamp = utc()
    windows = observatory.predictions(
        info["ra"], info["dec"], json.dumps([fit]), stamp[:10]
    )
    out = []
    for w in windows:
        if datetime.fromisoformat(w["time"]) <= datetime.fromisoformat(stamp):
            continue
        n = round((w["bkjd"] - fit["epoch"]) / fit["period"])
        sd = sigma(fit, cov, n)
        out.append(
            dict(
                w,
                cycle=n,
                sigma_min=sd,
                half_window_min=None
                if sd is None
                else round(30 * fit["hours"] + 3 * sd + 60, 1),
            )
        )
    gaia = c.execute("select gaia from coverage where kic=?", (k,)).fetchone()
    doc = dict(
        key=key,
        created=stamp,
        kic=k,
        gaia=gaia[0] if gaia else None,
        ra=info["ra"],
        dec=info["dec"],
        reference=info["reference"],
        curve=curve,
        fit=fit,
        covariance=cov,
        windows=out,
        source={
            n: sha(HERE / n) for n in ("evidence.py", "science.py", "observatory.py")
        },
        versions=fb.versions(),
        policy="Post-registration exposures only. Target PSF. At least two events, expected S/N >=5 for misses. Approximate geocentric UTC, no visibility cut.",
    )
    archive_sources([HERE / filename for filename in doc["source"]])
    digest = fb.identity(doc)
    write_json(DATA / (digest + ".json"), doc)
    with c:
        c.execute(
            "insert or ignore into predictions values(?,?,?,?)",
            (digest, k, stamp, json.dumps(doc, allow_nan=False)),
        )
    return digest


def outcome(plan, visit):
    fit = plan["fit"]
    cov = plan["covariance"]
    if fit != visit["result"].get("fit"):
        return
    # Exclude whole sectors beginning before registration and avoid duplicate cycles.
    cutoff = Time(datetime.fromisoformat(plan["created"])).tdb.jd - 2454833 + 0.01
    sectors = {
        v["sector"]: v
        for v in visit["result"]["sectors"]
        if v["used"] and v["start"] and v["start"] > cutoff
    }
    events = {}
    for v in visit["result"].get("events", {}).get("target", []):
        sector = sectors.get(v["quarter"])
        if not sector or sector.get("unresolved"):
            continue
        n = v["cycle"]
        expected = fit["epoch"] + fit["period"] * n
        if (
            abs(expected - v["bkjd"]) > 1e-6
            or not sector["start"] <= expected <= sector["end"]
        ):
            continue
        sd = sigma(fit, cov, n)
        if sd is None or 3 * sd > 30 * fit["hours"]:
            continue
        events.setdefault(n, dict(v, sigma_min=sd))
    stats = transit.estimate(list(events.values()))
    status = "No eligible future data" if not events else "Inconclusive"
    power = None
    if stats["error"]:
        power = fit["depth_ppm"] / stats["error"]
        if (
            stats["snr"] >= 5
            and stats["positive"] >= 0.6 * stats["n"]
            and abs(stats["depth"] - fit["depth_ppm"]) <= 3 * stats["error"]
        ):
            status = "Repeated at predicted times"
        elif power >= 5 and stats["snr"] < 2:
            status = "Sensitive miss"
    return dict(
        status=status,
        expected_snr=power,
        eligible_sectors=sorted(sectors),
        events=list(events.values()),
        test=stats,
    )


def logbf(rows, tau):
    # Integrate a single extra Gaussian depth with zero-mean N(0,tau^2) prior.
    if not rows:
        return 0.0
    y = np.array([r["depth_ppm"] for r in rows])
    err = np.maximum(1.0, [r["error_ppm"] for r in rows])
    w = err**-2
    return float(
        0.5 * ((w @ y) ** 2 / (w.sum() + tau**-2) - np.log1p(tau * tau * w.sum()))
    )


def robust(a, fit, seed):
    p, d, e = fit["period"], fit["hours"] / 24, fit["epoch"]
    rows = transit.events(a, p, d, e)
    secondary = transit.events(a, p, d, e + 0.5 * p)
    n = len(rows)
    if n < 4:
        return dict(n=n)
    y = np.array([r["depth_ppm"] for r in rows])
    err = np.array([r["error_ppm"] for r in rows])
    # Delete-one influence on equal-event weights with the same propagated floor as estimate().
    avg = (y.sum() - y) / (n - 1)
    var = np.maximum(
        ((y @ y - y * y) - (n - 1) * avg**2) / (n - 2),
        (err @ err - err * err) / (n - 1),
    )
    loo = avg * np.sqrt(n - 1) / np.sqrt(np.maximum(var, 1e-10))
    rng = np.random.default_rng(seed)
    q = np.array([r["quarter"] for r in rows])
    groups = np.unique(q)
    sums = np.array([y[q == v].sum() for v in groups])
    counts = np.array([(q == v).sum() for v in groups])
    idx = rng.integers(0, len(groups), (10000, len(groups)))
    boot = sums[idx].sum(1) / counts[idx].sum(1)
    sign = rng.choice([-1.0, 1.0], idx.shape) @ sums
    evidence = []
    for tau in (100.0, 1000.0, 10000.0):
        signal = logbf(rows, tau)
        double = sum(
            logbf([r for r in rows if r["cycle"] % 2 == j], tau) for j in (0, 1)
        )
        evidence.append(
            dict(
                prior_ppm=tau,
                constant_vs_flat=round(signal, 3),
                constant_vs_alternating=round(signal - double, 3),
                secondary_vs_flat=round(logbf(secondary, tau), 3),
            )
        )
    return dict(
        n=n,
        period=p,
        hours=fit["hours"],
        epoch=e,
        quarters=len(groups),
        depth=transit.estimate(rows),
        secondary=transit.estimate(secondary),
        delete_one_min_snr=round(float(loo.min()), 3),
        quarter_interval=np.round(np.percentile(boot, [2.5, 97.5]), 2).tolist(),
        sign_tail=(1 + int((sign >= y.sum() - 1e-8).sum())) / 10001,
        log_bayes=evidence,
        seed=seed,
        replicates=10000,
    )


def stats(c):
    for r in c.execute("""select r.id,substr(r.name,5) kic,r.review,g.summary from records r left join alternates a using(id)
 left join checks g on g.id=r.id and g.kind='gpu' where r.source='kepler' and (r.review=1 or a.id is not null) and r.id not in (select id from statistics)""").fetchall():
        d = fb.read(fb.resolve(r["id"]))
        with fits.open(fb.files(d["inputs"])["curve"]) as h:
            a = transit.series(h[1].data, "observed")
        if "screen" in d["params"]:
            srow = c.execute(
                "SELECT doc FROM screens WHERE id=?", (d["params"]["screen"],)
            ).fetchone()
            if srow:
                sdoc = json.loads(srow[0])
                if fb.identity(sdoc) == d["params"]["screen"]:
                    sres = sdoc["result"]
                    if sres.get("planets"):
                        a, _ = science.subtract(a, sres["planets"])
                    if sres.get("path") == "Masked" and sres.get("primary"):
                        p0 = sres["primary"]
                        per, dur, ep = p0["period"], p0["hours"] / 24, p0["epoch"]
                        out = abs((a[0] - ep + per / 2) % per - per / 2) > min(
                            0.68 * dur, 0.12 * per
                        )
                        a = a[:, out | (a[4] > transit.PARAMS["last_training_quarter"])]
        fit = d["result"]
        if not r["review"]:
            b = json.loads(r["summary"])["best"]
            fit = dict(b, hours=24 * b["duration"])
        result = robust(a, fit, int(r["id"][:12], 16))
        result.update(source=sha(HERE / "evidence.py"), run=r["id"])
        with c:
            c.execute(
                "insert or ignore into statistics values(?,?,?,?)",
                (r["id"], r["kic"], utc(), json.dumps(result, allow_nan=False)),
            )


def tic_rows(data, ra, dec):
    """Reject VOTable errors and partial neighbourhoods before caching them."""
    from astropy.coordinates import angular_separation

    lines = data.decode("utf-8-sig").splitlines()
    content = [line for line in lines if line.strip() and not line.startswith("#")]
    if ("#Name: IV/39/tic82" not in lines or len(content) < 4
            or content[0].split("\t") != ["TIC", "RAJ2000", "DEJ2000", "Tmag", "GAIA"]
            or not content[2].startswith("---") or len(content) >= 503
            or any("overflow" in line.lower() or "error" in line.lower()
                   for line in lines if line.startswith("#INFO"))):
        raise ValueError("Unverified TIC neighbourhood")
    records = []
    for row in csv.reader(content[3:], delimiter="\t"):
        tic, a, d, mag, _ = (x.strip() for x in row)
        a, d = float(a), float(d)
        if not tic.isdecimal() or not (0 <= a < 360 and -90 <= d <= 90):
            raise ValueError("Invalid TIC identity or coordinates")
        sep = math.degrees(angular_separation(*map(math.radians, (ra, dec, a, d)))) * 3600
        if not 0 <= sep <= 60.1:
            raise ValueError("Unexpected TIC field")
        records.append(dict(tic=tic, arcsec=round(sep, 3), mag=mag))
    return sorted(records, key=lambda r: r["arcsec"])


def tic(c, k, ra, dec):
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode(
        {
            "-source": "IV/39/tic82",
            "-c": f"{ra:.7f}{dec:+.7f}",
            "-c.rs": 60,
            "-out.max": 500,
            "-out": "TIC,RAJ2000,DEJ2000,Tmag,GAIA",
        }
    )
    # The generic text cache previously kept HTTP-200 errors indefinitely.
    # Only a verified replacement may move the URL pointer.
    from lab import fetch

    refs = []
    data = fetch(refs, url, validate=lambda raw: tic_rows(raw, ra, dec))
    payload = dict(input=refs[-1], tic=tic_rows(data, ra, dec))
    with c:
        c.execute("insert or replace into enrich values(?,?,?)",
                  (k, utc(), json.dumps(payload)))


def archive(c):
    for (
        row
    ) in c.execute("""select v.kic,v.digest from visits v where ephemeris!='null' and
 (not exists(select 1 from outcomes o join predictions p on o.id=p.id where p.kic=v.kic and o.visit=v.digest)
 or not exists(select 1 from predictions p where p.kic=v.kic and unixepoch(p.stamp)>unixepoch()-45*86400)) order by v.stamp desc limit 50""").fetchall():
        visit = fb.read(DATA / "watch" / (row["digest"] + ".json"))
        if not visit["info"].get("reference"):
            continue
        plan_id = register(c, visit["info"], visit["inputs"]["curve"])
        if not plan_id:
            continue
        plan = fb.read(DATA / (plan_id + ".json"))
        # Renew the planning horizon without moving the blind-test cutoff.
        original = next(
            (
                r[0]
                for r in c.execute(
                    "select id,doc from predictions where kic=? order by stamp",
                    (row["kic"],),
                )
                if json.loads(r[1])["key"] == plan["key"]
            ),
            plan_id,
        )
        test = outcome(fb.read(DATA / (original + ".json")), visit)
        if test:
            test["baseline"] = original
            with c:
                if test["status"] in ("Sensitive miss", "Repeated at predicted times"):
                    from programs import notify

                    notify(
                        c,
                        row["kic"],
                        "Prediction test",
                        test["status"],
                        row["digest"] + "-test",
                    )
                c.execute(
                    "insert or ignore into outcomes values(?,?,?,?)",
                    (plan_id, row["digest"], utc(), json.dumps(test, allow_nan=False)),
                )


def ingest(c, plan_id, path, instrument):
    # Local import only. Ground timestamps are BJD_TDB. Preserve raw files and duplicates by hash.
    if len(plan_id) != 64 or not all(v in "0123456789abcdef" for v in plan_id):
        raise ValueError("Invalid plan")
    plan = fb.read(DATA / (plan_id + ".json"))
    if (
        not c.execute("select 1 from predictions where id=?", (plan_id,)).fetchone()
        or not instrument.strip()
    ):
        raise ValueError("Unknown prediction or instrument")
    if path.stat().st_size > 64 * 1024**2:
        raise ValueError("CSV exceeds 64 MiB")
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    reader = csv.DictReader(raw.decode().splitlines())
    fields = reader.fieldnames
    if fields not in (
        ["bjd_tdb", "relative_flux", "sigma"],
        ["bjd_tdb", "rv_m_s", "sigma"],
    ):
        raise ValueError("Expected bjd_tdb,relative_flux,sigma or bjd_tdb,rv_m_s,sigma")
    t, y, err = np.asarray([[float(r[f]) for f in fields] for r in reader]).T
    if (
        len(t) < 3
        or np.any(np.diff(t) <= 0)
        or not np.isfinite(t + y + err).all()
        or min(err) <= 0
        or t[-1] > Time.now().tdb.jd + 0.01
        or t[0] < 2400000
    ):
        raise ValueError(
            "Require finite, chronological measurements with positive uncertainty"
        )
    fit = plan["fit"]
    p = fit["period"]
    delta = t - 2454833 - fit["epoch"]
    data = dict(
        plan=plan_id,
        instrument=instrument,
        input=digest,
        kind=fields[1],
        points=len(t),
        post_registration=bool(
            t[0] > Time(datetime.fromisoformat(plan["created"])).tdb.jd + 0.01
        ),
        start=t[0],
        end=t[-1],
    )
    if fields[1] == "relative_flux":
        if not 0.9 < np.median(y) < 1.1:
            raise ValueError("Normalize flux to unity")
        data["events"] = transit.events(
            np.array([t - 2454833, y, err, y, np.zeros_like(t)]),
            p,
            fit["hours"] / 24,
            fit["epoch"],
        )
        data["test"] = transit.estimate(data["events"])
    else:
        design = (
            np.column_stack([np.ones(len(t)), -np.sin(2 * np.pi * delta / p)])
            / err[:, None]
        )
        if np.linalg.matrix_rank(design) < 2:
            raise ValueError("No RV phase coverage")
        cov = np.linalg.inv(design.T @ design)
        data.update(
            circular_k_ms=float((cov @ design.T @ (y / err))[1]),
            formal_sigma_ms=float(np.sqrt(cov[1, 1])),
        )
    dest = RAW / digest
    if not dest.exists():
        import tempfile, os

        with tempfile.NamedTemporaryFile(dir=RAW, delete=False) as f:
            f.write(raw)
        os.replace(f.name, dest)
    if sha(dest) != digest:
        raise ValueError("Changed evidence")
    key = fb.identity(data)
    with c:
        c.execute(
            "insert or ignore into observations values(?,?,?,?)",
            (key, plan_id, utc(), json.dumps(data, allow_nan=False)),
        )
    print(key)


def main(c):
    import fcntl

    lock = (DATA / "evidence.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    tic_retry = {}
    while True:
        for fn in (stats, archive):
            try:
                fn(c)
            except Exception:
                traceback.print_exc()
        now = time.time()
        ran = 0
        for (
            k,
            a,
            b,
        ) in c.execute("""select distinct e.kic,s.ra,s.dec from statistics e join stars s using(kic)
    where e.kic not in (select kic from enrich) order by e.kic""").fetchall():
            if tic_retry.get(k, (0, 0))[0] > now:
                continue
            try:
                tic(c, k, a, b)
                tic_retry.pop(k, None)
            except Exception:
                traceback.print_exc()
                attempts = tic_retry.get(k, (0, 0))[1] + 1
                tic_retry[k] = (time.time() + min(86400, 600 * 2 ** min(attempts, 7)), attempts)
            ran += 1
            time.sleep(3)
            if ran >= 5:
                break
        time.sleep(180)


if __name__ == "__main__":
    c = connect()
    if len(sys.argv) == 5 and sys.argv[1] == "import":
        ingest(c, sys.argv[2], Path(sys.argv[3]), sys.argv[4])
    elif len(sys.argv) == 1:
        main(c)
    else:
        raise SystemExit('evidence.py import PLAN_SHA256 measurements.csv "Instrument"')
