"""Derived performance and evidence for the private observatory. Never assigns discovery status."""

import json, math, time, sqlite3, threading
from bisect import bisect_left
from contextlib import closing
from functools import lru_cache
import numpy as np
from astropy.io import fits
from common import DB, DATA, HERE, fb, sha, utc
import vetting
import shortlist
import replication
import investigate
from programs import ALLOCATION


VET_SOURCE = sha(HERE / "vetting.py")


@lru_cache(maxsize=128)
def check_curve(run, kic, period, hours, epoch):
    report = fb.read(fb.resolve(run))
    curve = report["inputs"]["curve"]
    path = fb.files({"curve": curve})["curve"]
    with fits.open(path) as hd:
        if (
            hd[0].header["KEPLERID"] != int(kic)
            or hd[0].header["HLSPID"] != "KBONUS-BKG"
        ):
            raise ValueError("Wrong target for binary checks")
        result = vetting.assess(hd[1].data, period, hours, epoch)
    return dict(result, source=VET_SOURCE, curve=curve["sha256"], run=run)


def current(c):
    row = c.execute(
        "select version,doc from surveys order by rowid desc limit 1"
    ).fetchone()
    if not row:
        raise ValueError("Coverage not ready")
    return dict(version=row[0], **json.loads(row[1]))


@lru_cache(maxsize=1)
def static(version):
    with closing(sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=10)) as c:
        c.execute("begin")
        if current(c)["version"] != version:
            raise ValueError("Survey refreshed")
        # Four little-endian 32-bit fields. Keep KIC identifiers as integers.
        rows = c.execute("""select cast(s.kic as integer),s.ra,s.dec,case a.dr when 'complete' then 3 when 'partial' then 2 when 'outside' then 1 else 0 end
   from coverage a join stars s using(kic)""")
        return np.fromiter(
            rows, dtype=[("k", "<u4"), ("ra", "<f4"), ("dec", "<f4"), ("dr", "<u4")]
        ).tobytes()


def marks(c):
    marks = {k: 4 if n else 0 for k, n in c.execute("select kic,trials from screens")}
    marks.update(
        {
            r[0]: 5
            for r in c.execute(
                "select kic from screens where promoted=1 and audit=0 and exists(select 1 from jobs j where j.lane='confirm' and j.key=screens.kic and j.finished is null)"
            )
        }
    )
    marks.update(
        {
            r[0]: 5
            for r in c.execute(
                "select kic from profiles where json_extract(payload,'$.extended') is not null or json_extract(payload,'$.flag') is not null"
            )
        }
    )
    marks.update(
        {
            r[0]: 6
            for r in c.execute(
                "select substr(r.name,5) from records r left join alternates a using(id) where r.source='kepler' and (r.review or a.id is not null)"
            )
        }
    )
    for k, raw in c.execute(
        "select kic,links from coverage where kic in (select kic from statistics)"
    ):
        if any(v.get("same") and v["source"] == "report" for v in json.loads(raw)):
            marks[k] = 4
    return marks


def interval(x, n):
    if not n:
        return None
    z = 1.96
    p = x / n
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    m = (p + z * z / (2 * n)) / (1 + z * z / n)
    return [max(0, m - h), min(1, m + h)]


def brief(n, k):
    return dict(n=n, passed=k, interval=interval(k, n))


def measure(r):
    return max(
        [0.0]
        + [
            min(v["training"].get("snr") or 0, v["holdout"].get("snr") or 0)
            for v in (r, r.get("extended"))
            if v and v.get("period") and not v["flags"]
        ]
    )


def resolution(n, tests):
    if not n or not tests:
        return None
    scale = n * float(np.sum(1.0 / np.arange(1, n + 1))) / 0.05
    return dict(
        stars=n,
        scored=len(tests),
        limited=sum(v["resolution_limited"] for v in tests.values()),
        first_rank_min=math.ceil(scale) - 1,
        last_rank_min=math.ceil(scale / len(tests)) - 1,
        best_null_n=max(v["null_n"] for v in tests.values()),
    )


def multiplicity(c, n):
    # Trial unit is one star including all conditional paths. Treat failures as p=1.
    # Use the most conservative tail across three surrogate families within cohort.
    nulls = {}
    for g, h, s, grid in c.execute(
        """select json_extract(doc,'$.star.bucket'),kind,max(score),coalesce(json_extract(doc,'$.grid'),'cubic-frequency-v2') from trials where kind in ('inverse','block','scramble') and json_extract(doc,'$.trials')>0 group by 1,2,4,kic"""
    ):
        nulls.setdefault((g, h, grid), []).append(s)
    for group in nulls.values():
        group.sort()
    tests = []
    for (
        k,
        g,
        doc,
    ) in c.execute("""select s.kic,coalesce(nullif(d.bucket,'focus'),a.bucket),s.doc
 from screens s join coverage a using(kic) left join dispatch d using(kic)
 where s.trials>0 and ((s.promoted and not s.audit) or exists(select 1 from profiles p where p.kic=s.kic and json_extract(payload,'$.extended') is not null))"""):
        r = json.loads(doc)["result"]
        value = measure(r)
        if value <= 0:
            continue
        tails = []
        null_counts = []
        exceedances = []
        grid_ver = r.get("grid") or "cubic-frequency-v2"
        for kind in ("inverse", "block", "scramble"):
            data = nulls.get((g, kind, grid_ver), [])
            null_counts.append(len(data))
            exceedances.append(len(data) - bisect_left(data, value))
            tails.append((1 + exceedances[-1]) / (1 + len(data)))
        periods = [
            v["period"]
            for v in (r, r.get("extended"))
            if v
            and v.get("period")
            and not v["flags"]
            and measure({**v, "extended": None}) == value
        ]
        tests.append(
            (max(tails), k, value, periods, min(null_counts), sum(exceedances))
        )
    tests.sort()
    harmonic = float(np.sum(1.0 / np.arange(1, n + 1)))
    q = 1.0
    out = {}
    for i in range(len(tests) - 1, -1, -1):
        p, k, value, periods, null_n, exceed = tests[i]
        q = min(q, p * n * harmonic / (i + 1))
        # The loosest BY cutoff uses the last scored rank. This is an
        # optimistic lower bound, never a replacement for actual step-up q.
        cutoff = 0.05 * len(tests) / (n * harmonic)
        out[k] = dict(
            tail=p,
            adjusted=q,
            score=value,
            periods=periods,
            null_n=null_n,
            tail_floor=1 / (1 + null_n),
            exceedances=exceed,
            resolution_limited=1 / (1 + null_n) > cutoff,
        )
    return out


_lock = threading.Lock()


@lru_cache(maxsize=1)
def tally(period):
    with closing(sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=10)) as c:
        c.row_factory = sqlite3.Row
        c.execute("begin")
        meta = current(c)
        counts = dict(c.execute("select dr,count(*) from coverage group by dr"))
        groups = {
            b: dict(size=n, done=0, assigned=0, last_hour=0)
            for b, n in c.execute(
                "select bucket,count(*) from coverage group by bucket"
            )
        }
        cut = utc(time.time() - 3600)
        for b, n, recent in c.execute(
            "select a.bucket,count(*),sum(s.stamp>=?) from screens s cross join coverage a using(kic) where s.trials>0 group by 1",
            (cut,),
        ):
            groups[b].update(done=n, last_hour=recent)
        for b, n in c.execute("select bucket,count(*) from dispatch group by bucket"):
            groups.setdefault(b, {})["assigned"] = n
        n = c.execute("select count(*) from screens where trials>0").fetchone()[0]
        confirmed = c.execute(
            """select count(distinct s.kic) from screens s join records r on r.name='KIC '||s.kic where s.trials>0 and r.source='kepler' and r.review=1 and s.promoted=1 and s.audit=0"""
        ).fetchone()[0]
        tests = multiplicity(c, n)
        trials = {}
        bins = {}
        cpu = {}
        stamp = None
        for (
            kind,
            total,
            passed,
            recovered,
            last,
            checks,
            kept,
        ) in c.execute("""select kind,count(*),sum(passed),sum(recovered),max(stamp),count(json_extract(doc,'$.cpu.status')),sum(json_extract(doc,'$.cpu.status')='Needs review') from trials
   where json_extract(doc,'$.trials')>0 and json_extract(doc,'$.params.skipped') is null group by kind"""):
            stamp = max(stamp or "", last)
            trials[kind] = brief(
                total, (recovered or 0) if kind == "planet" else (passed or 0)
            )
            cpu[kind] = brief(checks, kept or 0)
        for rr, pp, count, hits in c.execute(
            """select json_extract(doc,'$.params.radius') r,case when json_extract(doc,'$.params.period')<10 then '1.2–10' when json_extract(doc,'$.params.period')<60 then '10–60' else '60–200' end d,count(*),sum(recovered) from trials where kind='planet' and recovered is not null and json_extract(doc,'$.trials')>0 group by 1,2 order by 1,2"""
        ):
            bins.setdefault(str(rr), {})[pp] = brief(count, hits)
        # Restrict this downstream denominator to recovered injections at
        # their own period. Old, untested rows must never count as passes.
        reviewed = {}
        for kind, state, count in c.execute(
            """select kind,json_extract(doc,'$.vetting.state'),count(*) from trials
               where json_extract(doc,'$.vetting.source')=?
                 and json_extract(doc,'$.cpu.status')='Needs review'
                 and abs(json_extract(doc,'$.cpu.period') / json_extract(doc,'$.params.period') - 1)<0.0002
               group by 1,2""",
            (VET_SOURCE,),
        ):
            reviewed.setdefault(kind, {})[state] = count
        neg = [v for k, v in trials.items() if k in ("block", "scramble", "inverse")]
        noise = brief(sum(v["n"] for v in neg), sum(v["passed"] for v in neg))
        nf, valid, hits, tracks, links, stackstamp = c.execute(
            """select count(*),count(json_extract(doc,'$.control.recovered')),sum(json_extract(doc,'$.control.recovered')),sum(json_array_length(doc,'$.tracks')),sum(json_array_length(doc,'$.links')),max(stamp) from stacks"""
        ).fetchone()
        outcomes = dict(
            c.execute(
                """select json_extract(o.doc,'$.status'),count(*) from outcomes o join predictions p on p.id=o.id join visits v on p.kic=v.kic and o.visit=v.digest where p.rowid=(select max(rowid) from predictions where kic=p.kic) group by 1"""
            )
        )
        challenge = DATA / "nasa-challenge.json"
        nasa = None
        if challenge.exists():
            digest = json.loads(challenge.read_text())["digest"]
            reference = fb.read(DATA / (digest + ".json"))
            nasa = dict(digest=digest, tests=[])
            for group in [1, 2, 3]:
                subset = [r for r in reference["rows"] if r["group"] == group]
                results = [r["test"] for r in subset if r.get("test")]
                nasa["tests"].append(
                    dict(
                        group=group,
                        n=len(results),
                        passes=sum(not q["flags"] for q in results),
                        matched=sum(q["matched"] and not q["flags"] for q in results),
                        missing=len(subset) - len(results),
                    )
                )
        panel = DATA / "panel/status.json"
        trial = DATA / "download-trial.json"
        transfers = None
        if trial.exists():
            result = json.loads(trial.read_text())
            transfers = {field: result[field] for field in ("state", "accepted", "limit", "stamp")}
            transfers["windows"] = [dict(slots=w["slots"], samples=len(w["samples"]),
                usable_per_hour=w.get("usable_per_hour")) for w in result["windows"]]
        diagnostics = None
        if c.execute("select 1 from sqlite_master where name='diagnostics'").fetchone():
            diagnostics = dict(c.execute("""select count(d.digest) as done,count(d.error) as errors,
              count(*) as eligible from screens s left join diagnostics d on d.screen=s.id
              where s.trials>0 and ((s.promoted and not s.audit) or exists(
                 select 1 from profiles p where p.kic=s.kic
                 and json_extract(payload,'$.extended') is not null))""").fetchone())
        return dict(
            panel=json.loads(panel.read_text()) if panel.exists() else None,
            transfers=transfers, diagnostics=diagnostics,
            nasa=nasa,
            stamp=utc(),
            catalog=meta,
            counts=counts,
            groups=groups,
            allocation=ALLOCATION,
            scanned=n,
            review=confirmed,
            review_per_million=round(confirmed * 1e6 / n, 1) if n else None,
            tests=tests,
            resolution=resolution(n, tests),
            noise=noise,
            trials=trials,
            cpu=cpu,
            vetting=dict(source=VET_SOURCE, counts=reviewed),
            bins=bins,
            latest_trial=stamp,
            protocols=[
                dict(r)
                for r in c.execute(
                    """select coalesce(json_extract(doc,'$.grid'),'cubic-frequency-v2') grid,kind,count(*) n,sum(passed) passed,sum(recovered) recovered from trials where json_extract(doc,'$.trials')>0 and json_extract(doc,'$.params.skipped') is null group by 1,2"""
                )
            ],
            plans=c.execute("select count(distinct kic) from predictions").fetchone()[
                0
            ],
            outcomes=outcomes,
            motion=dict(
                fields=nf,
                partial=[
                    dict(r)
                    for r in c.execute(
                        "select p.* from partial_stacks p join jobs j on j.key=p.key and j.lane='ztf' where j.finished is null"
                    )
                ],
                deferred=c.execute(
                    "select count(*) from jobs where lane='ztf' and finished is null and attempts>0"
                ).fetchone()[0],
                tracks=tracks or 0,
                links=links or 0,
                control=brief(valid, hits or 0),
                latest=stackstamp,
            ),
        )


def summary():
    with _lock:
        return tally(int(time.time() / 90))


def same_signal(event, prediction):
    """A repeat of another signal on the same star cannot validate this one."""
    p = event.get("period")
    if not p or abs(prediction["period"] / p - 1) >= 0.0002:
        return False
    offset = math.remainder(prediction["epoch"] - event["epoch"], p)
    return abs(offset) <= event["hours"] / 48


def info(c, star):
    k = star["kic"]
    row = c.execute("select * from coverage where kic=?", (k,)).fetchone()
    if not row:
        return
    v = dict(row)
    for key in ("links", "details"):
        v[key] = json.loads(v[key])
    for report in shortlist.reports(k):
        if not any(r.get("url") == report["url"] and r.get("same") for r in v["links"]):
            v["links"].append(report)
    latest = current(c)
    v.update(hours=latest["hours"], version=latest["version"], stamp=latest["stamp"])
    for name, table in [("evidence", "statistics"), ("near", "enrich")]:
        r = c.execute(
            f"select doc from {table} where kic=? order by stamp desc limit 1", (k,)
        ).fetchone()
        if r:
            v[name] = json.loads(r[0])
    survey = summary()
    v["adjustment"] = survey["tests"].get(k)
    if survey.get("diagnostics"):
        diag = c.execute("""select d.digest,s.id from screens s join diagnostics d on d.screen=s.id
              where s.kic=? and d.error is null""", (k,)).fetchone()
        if diag:
            report = fb.read(DATA / "resampling" / (diag[0] + ".json"))
            if report["screen"] != diag[1] or report["kic"] != str(k):
                raise ValueError("Mismatched conditional diagnostic")
            v["resampling"] = dict(digest=diag[0], **report)
    plan = c.execute(
        "select id from predictions where kic=? order by stamp desc limit 1", (k,)
    ).fetchone()
    if plan:
        doc = fb.read(DATA / (plan[0] + ".json"))
        out = c.execute(
            "select doc from outcomes where id=? order by stamp desc limit 1",
            (plan[0],),
        ).fetchone()
        v["plan"] = dict(
            id=plan[0],
            created=doc["created"],
            windows=doc["windows"],
            fit=doc["fit"],
            outcome=json.loads(out[0]) if out else None,
            external=[
                json.loads(r[0])
                for r in c.execute(
                    "select doc from observations where plan=?", (plan[0],)
                )
            ],
        )
    sr = c.execute("select doc from screens where kic=?", (k,)).fetchone()
    if sr:
        d = json.loads(sr[0])
        result = d["result"]
        v["searched"] = dict(
            stamp=d["created"],
            trials=result["trials"],
            masked="masked" in result,
            extended="extended" in result,
        )
    period = (v.get("evidence") or {}).get("period") or (star.get("run") or {}).get(
        "period"
    )
    if period:
        for ref in v["links"]:
            if ref["period"]:
                ref["ratio"] = next(
                    (
                        x
                        for x in [1, 0.5, 2, 3, 1 / 3, 4, 0.25]
                        if abs(period / ref["period"] / x - 1) < 0.002
                    ),
                    None,
                )
    ev = v.get("evidence", {})
    if ev.get("run"):
        try:
            v["vetting"] = check_curve(
                ev["run"], k, ev["period"], ev["hours"], ev["epoch"]
            )
        except (KeyError, TypeError, ValueError, OSError):
            v["vetting"] = dict(
                state="incomplete", blockers=["Binary and blend checks unavailable"]
            )
        blockers = list(v["vetting"]["blockers"])
        if any(x.get("ratio") or x.get("same") for x in v["links"]):
            blockers.append("Same target or period harmonic in a catalog")
        if not v.get("near"):
            blockers.append("TIC neighborhood pending")
        if (ev.get("secondary", {}).get("snr") or 0) >= 3 or any(
            x["secondary_vs_flat"] > 5 for x in ev.get("log_bayes", [])
        ):
            blockers.append("Check the half-cycle signal for a secondary eclipse")
        if (ev.get("delete_one_min_snr") or 0) < 5 or ev.get("quarter_interval", [0])[
            0
        ] <= 0:
            blockers.append("Weak event or quarter stability")
        run = c.execute(
            "select review from records where id=?", (ev["run"],)
        ).fetchone()
        kind = "pixel" if run and run[0] else "pixel_gpu"
        pixel = c.execute(
            "select summary,digest from checks where id=? and kind=?", (ev["run"], kind)
        ).fetchone()
        px = json.loads(pixel[0]) if pixel else {}
        offsets = [
            r["offset"]
            for r in (px.get("quarters") or [px])
            if r.get("covered") and r.get("offset") is not None
        ]
        if run and run[0]:
            pos = c.execute(
                "select ra,dec from records where id=?", (ev["run"],)
            ).fetchone()
            v["prefilter"] = shortlist.assess(
                c, dict(v, ra=pos[0], dec=pos[1]), px.get("quarters") or [px]
            )
            v["prefilter"]["pixels"] = pixel[1] if pixel else None
            blockers.extend(b for b in v["prefilter"]["holds"] if b not in blockers)
        if offsets:
            median = round(float(np.median(offsets)), 2)
            v["centroids"] = dict(
                n=len(offsets),
                median=median,
                maximum=max(offsets),
                outside=sum(x > 4 for x in offsets),
            )
            if median > 4:
                blockers.append(
                    f"Median difference-image offset {median}″. Inspect nearby stars"
                )
            elif max(offsets) > 4:
                blockers.append(
                    "Offset varies across apertures. Inspect individual quarters"
                )
        if len(offsets) < 2:
            blockers.append(
                "Insufficient independent quarter coverage for source location"
            )
        adj = v["adjustment"]
        plan = v.get("plan") or {}
        outcome = (plan.get("outcome") or {}).get("status")
        sealed = replication.current(c, plan["id"]) if plan else None
        matched = bool(
            adj and any(abs(period / p - 1) < 0.0002 for p in adj["periods"])
        )
        adjusted = matched and adj["adjusted"] <= 0.05
        repeated = outcome == "Repeated at predicted times"
        # A sealed independent experiment can support a *private* follow-up
        # only when search calibration cannot resolve the tail. Never override
        # an informative negative result, catalogue veto or a different period.
        independent = bool(sealed and sealed["passed"])
        sparse = bool(
            matched
            and adj["resolution_limited"]
            and adj["null_n"] >= 100
            and adj["exceedances"] == 0
        )
        if not adjusted and not (independent and sparse):
            blockers.append("Insufficient evidence after multiple searches")
        if not repeated and not independent:
            blockers.append("Independent prediction not reproduced yet")
        if outcome == "Sensitive miss" or (sealed and not independent):
            blockers.append("Contradictory or inconclusive replication")
        if plan and not same_signal(ev, plan["fit"]):
            blockers.append("Prediction belongs to a different transit ephemeris")
        if run and run[0]:
            f = v["prefilter"]
            gaia = f["records"].get("Gaia", {}).get("value")
            model = (
                investigate.lookup(
                    "Kepler", investigate.model_inputs(ev["run"], f["target"], gaia)
                )
                if gaia
                else None
            )
            v["models"] = model
            blockers.extend(
                model["result"]["holds"]
                if model
                else ["Planet and binary comparison pending"]
            )
        v["replication"] = dict(
            sealed=sealed,
            tess=outcome,
            search_adjusted=bool(adjusted),
            private_route="sealed photometry"
            if independent
            else ("prospective TESS" if repeated else None),
            discovery_submission=False,
        )
        v["review"] = dict(
            blockers=blockers,
            status="Hold for evidence" if blockers else "Ready for internal review",
        )
    return v
