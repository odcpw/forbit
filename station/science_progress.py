"""Operational outcomes. This reads reports and never changes decisions or opens reserved flux."""

from collections import Counter
from contextlib import closing
import json
import hashlib
import sqlite3
import time
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import calibration_plan
import expert
import metrics
import model_check
import related_signals
import shortlist
from common import DATA, DB, HERE, fb, utc, write_json

REPORT = DATA / "science-progress.json"


def rate(hits, total, scale=100):
    return round(scale * hits / total, 2) if total else None


def trials():
    """Only display pinned published scorecards. No access to visit files."""
    out = {}
    for study, digest in {
        "coverage24": "76a868b3452b3a509d30bf474c9ff2d7360c55aaae41e89775da920d6251892b",
        "reserve23": "3a4ed856a9e32b0e35b366a343ed7b6a8ee057f3b3d482d34f6ed57d17864be0",
        "link23": "37ee7ab18cb7c6fb025ab97570ef70c012826c4630b91f1b696bdbe390833348",
    }.items():
        try:
            raw = (HERE.parent / "research" / study / "results.json").read_bytes()
        except OSError:
            continue
        if hashlib.sha256(raw).hexdigest() != digest:
            continue
        summary = json.loads(raw)["summary"]
        if study == "link23":
            n = summary["selected"]
            summary["per_thousand"] = {
                key: rate(value, n, 1000)
                for key, value in summary["totals"]["gravity"].items()
            }
        out[study] = summary
    return out


def panel():
    """Recount held-aside controls from completed host reports only. Do not read the reserve."""
    root = DATA / "panel"
    info = json.loads((root / "status.json").read_bytes())
    manifest = fb.read(root / (info["manifest"] + ".json"))
    prior = json.loads((root / "overlap.json").read_bytes())
    seen = set(prior["hosts"])
    if len(seen) != info["overlap"]:
        raise ValueError("Panel overlap record changed")
    totals = Counter()
    clean = Counter()
    checked = set()
    for row in manifest["controls"]:
        if row["reserved"]:
            continue
        k = row["kepid"]
        for v in (info["version"], *info["reused"]):
            folder = root / v
            ptr = folder / (k + ".done")
            if not ptr.is_file():
                continue
            doc = fb.read(folder / (ptr.read_text().strip() + ".json"))
            if doc["star"] != row or doc["version"] != v or k in checked:
                raise ValueError("Changed control or duplicate host")
            checked.add(k)
            kinds = set()
            for name, method, hit in doc["results"]:
                if method != "station_detector":
                    continue
                if name in kinds or type(hit) is not bool:
                    raise ValueError("Repeated or missing control")
                kinds.add(name)
                totals[name, hit] += 1
                if k not in seen:
                    clean[name, hit] += 1
            if kinds != {row["koi_disposition"], "BLOCK", "PLANET", "BINARY"}:
                raise ValueError("Incomplete control")
            break
    if len(checked) != info["completed"]:
        raise ValueError("Control cohort changed")
    out = {}
    for r in info["rates"]:
        if r["detector"] != "station_detector":
            continue
        kind = r["kind"]
        if (totals[kind, True], totals[kind, False]) != (r["hits"], r["n"] - r["hits"]):
            raise ValueError("Control rate mismatch")
        hits = clean[kind, True]
        n = hits + clean[kind, False]
        out[kind] = dict(
            hits=hits,
            n=n,
            per_thousand=rate(hits, n, 1000),
            wilson_per_thousand=[round(x * 1000, 2) for x in metrics.interval(hits, n)]
            if n
            else None,
        )
    return dict(
        version=info["version"],
        stamp=info["stamp"],
        completed=len(checked),
        overlap=len(checked & seen),
        excluded=info["excluded"],
        rates=out,
    )


def timing(c):
    # Renewals share one clock. Count the latest plan per star once, and
    # never credit a historical refit as an independent observation.
    stats = Counter()
    for plan, k in c.execute("""SELECT id,kic FROM (SELECT id,kic,
       row_number() over(partition by kic order by stamp desc,rowid desc) seq FROM predictions)
       where seq=1"""):
        stats["hosts"] += 1
        row = c.execute(
            "select doc from outcomes where id=? order by stamp desc,rowid desc limit 1",
            (plan,),
        ).fetchone()
        if not row:
            stats["pending"] += 1
            continue
        item = json.loads(row[0])
        if not item.get("events"):
            stats["no_data"] += 1
            continue
        stats["eligible"] += 1
        stats["repeat"] += int(item["status"] == "Repeated at predicted times")
        stats["sensitive_miss"] += int(item["status"] == "Sensitive miss")
    return {
        k: stats[k]
        for k in ("hosts", "pending", "no_data", "eligible", "repeat", "sensitive_miss")
    } | {"repeat_pct": rate(stats["repeat"], stats["eligible"])}


def reviews(c, reports, tests):
    stats = Counter()
    linked = set()
    sources = Counter()
    shortlist_hosts = []
    now = time.time()
    for target, e in reports.items():
        f = e.get("prefilter") or {}
        star = f.get("target") or {}
        k = star.get("kic")
        ev = e["statistics"]
        if not k or target != "KIC " + k or ev["run"] != e["run"]:
            stats["missing"] += 1
            continue
        current = c.execute(
            "select id from statistics where kic=? order by stamp desc limit 1", (k,)
        ).fetchone()
        if not current or current[0] != e["run"] or k in linked:
            stats["missing"] += 1
            continue
        linked.add(k)
        records = f.get("records", {})
        valid = {
            name
            for name in shortlist.SOURCES
            if "value" in records.get(name, {}) and records[name]["expires"] > now
        }
        sources.update(valid)
        verified = len(valid) == len(shortlist.SOURCES)
        stats["external"] += int(verified)
        offsets = f.get("offsets", [])
        localized = len({x["quarter"] for x in offsets}) >= 2 and all(
            0 <= x["offset"] < 2 for x in offsets
        )
        stats["position"] += int(localized)
        adj = tests.get(k)
        same = bool(
            adj and any(abs(ev["period"] / p - 1) < 0.0002 for p in adj["periods"])
        )
        # Require an actual matching screen before attributing work to GPU time.
        stats["position_matched"] += int(same and localized)
        fresh = verified and f.get("status") == "Internal shortlist" and not f["holds"]
        if fresh:
            shortlist_hosts.append(dict(kic=k, blockers=e["blockers"]))
        stats["adjusted"] += int(same and adj["adjusted"] <= 0.05)
        # Reuse the actual read-only eligibility check. A cached decision
        # alone cannot establish independent support for follow-up.
        if fresh and not e["blockers"]:
            key = c.execute(
                "select digest from lab_result where lane='Kepler' and target=?",
                (target,),
            ).fetchone()[0]
            try:
                expert.eligible(c, key)
            except ValueError:
                continue
            stats["independent"] += 1
    n = len(reports)
    seconds, missing = (
        c.execute("""select sum(seconds),sum(seconds is null or seconds<=0)
                                   from screens where trials>0""").fetchone()
    )
    hours = seconds / 3600 if seconds and not missing else None
    return dict(
        hosts=n,
        shortlist=len(shortlist_hosts),
        shortlist_hosts=shortlist_hosts,
        catalogues={name: sources[name] for name in shortlist.SOURCES},
        **{
            k: stats[k]
            for k in (
                "external",
                "position",
                "adjusted",
                "independent",
                "missing",
                "position_matched",
            )
        },
        screen_hours=round(hours, 4) if hours else None,
        position_per_hour=rate(stats["position_matched"], hours, 1),
        position_pct=rate(stats["position"], n),
        supported_per_100=rate(stats["independent"], n),
    )


def delivery(c, packets):
    """A few old successes must not hide a backlog which has stopped moving."""
    row = model_check.delivery(c, packets)
    now = time.time()
    changed = now
    if row["visible"] < row["eligible"]:
        try:
            previous = json.loads(REPORT.read_bytes())["models"]
            if all(previous[k] == row[k] for k in ("eligible", "fitted", "visible")):
                changed = min(now, float(previous["changed"]))
        except (OSError, ValueError, KeyError, TypeError):
            pass
    return dict(row, changed=changed, stalled=now - changed >= 1800)


def report(c):
    c.execute("BEGIN")
    stars = c.execute("select count(*) from screens where trials>0").fetchone()[0]
    tests = metrics.multiplicity(c, stars) if stars else {}
    packets = model_check.packets(c)
    out = dict(
        stamp=utc(),
        models=delivery(c, packets),
        timing=timing(c),
        trials=trials(),
        reviews=reviews(c, packets, tests),
        resolution=calibration_plan.summary(c, stars=stars, tests=tests),
        related=related_signals.summary(c),
        promoted=False,
    )
    c.rollback()
    try:
        out["controls"] = panel()
    except (OSError, KeyError, ValueError, TypeError):
        out["controls"] = None
    return out


if __name__ == "__main__":
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True, timeout=10)) as db:
        db.row_factory = sqlite3.Row
        doc = report(db)
    if sys.argv[1:] == ["--publish"]:
        write_json(REPORT, doc)
    elif sys.argv[1:]:
        raise SystemExit("Use --publish for the private dashboard")
    print(json.dumps({k: v for k, v in doc.items() if k != "related"}, allow_nan=False))
