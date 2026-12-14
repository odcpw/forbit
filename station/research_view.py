"""Read only completed measurements and explicit public counters. Never open trial rows."""

import datetime as dt
from functools import lru_cache
import json
import math
import re
import sqlite3
from contextlib import closing
import reservoir as store
from common import DATA, fb

STATES = {
    "Yielding to survey",
    "Waiting for arrivals",
    "Waiting for release",
    "Pausing additional transfers",
    "Resuming next poll",
    "Reserving bandwidth for new exposures",
    "Subscribed",
    "Receiving",
    "Capturing",
    "Retrying",
    "Storage pause",
    "Thermal pause",
    "Waiting for new hosts",
    "Blind comparison",
    "Closed",
    "Stopped for integrity check",
    "kepler",
    "k2",
    "blind",
    "Waiting",
    "Waiting for data",
    "Auditing",
    "Monitoring",
    "Daily transfer budget reached",
    "Sampling latest",
    "Sampling recent",
    "Sampling backfill",
    "Caught up",
    "Replaying",
    "Backfill",
    "Processing",
    "Running",
}


def number(x):
    if type(x) in (int, float) and math.isfinite(x):
        return x


def numbers(obj, keys):
    return {k: number(obj.get(k)) for k in keys.split()}


def date(x):
    if isinstance(x, str):
        try:
            t = dt.datetime.fromisoformat(x.replace("Z", "+00:00"))
            if t.tzinfo:
                return t.astimezone(dt.timezone.utc).isoformat(timespec="seconds")
        except ValueError:
            pass


def worker(obj):
    state = obj.get("state")
    return dict(
        state=state if state in STATES else "Unknown", stamp=date(obj.get("stamp"))
    )


def read(name):
    try:
        return json.loads((store.HOME / (name + ".json")).read_bytes())
    except (ValueError, OSError):
        return {}


def checksum(x):
    return x if isinstance(x, str) and re.fullmatch("[a-f0-9]{64}", x) else None


@lru_cache(maxsize=8192)
def batch_checks(number, digest):
    """Use the archived endpoint on completed groups only."""
    import cycle_replay

    with closing(store.read(store.path("analysis"))) as c:
        n = json.loads(c.execute("select doc from protocol").fetchone()[0])["batch"]
        rows = [
            json.loads(x)
            for (x,) in c.execute(
                "select doc from blind where id between ? and ? order by id",
                ((number - 1) * n + 1, number * n),
            )
        ]
    if len(rows) != n or cycle_replay.digest(rows) != digest:
        raise ValueError("Unverified measurements")
    results = {}
    for method in ("baseline", "candidate"):
        triggers = wrong = aliases = 0
        for row in rows:
            if "cases" not in row:
                continue
            cases = row["cases"]
            triggers += any(
                cases[k][method] for k in ("unchanged", "sinusoid", "flare")
            )
            peaks = cases["signal"][method]
            if peaks and not any(
                cycle_replay.hit(p, row["truth"], row["edges"]) for p in peaks
            ):
                wrong += 1
                aliases += any(
                    abs(p["period"] / row["truth"]["period"] / r - 1) <= 0.0002
                    for p in peaks
                    for r in (0.5, 2, 1 / 3, 3, 0.25, 4, 2 / 3, 1.5)
                )
        results[method] = dict(triggers=triggers, wrong=wrong, aliases=aliases)
    return results


@lru_cache(maxsize=2)
def ledger(minute):
    result = []
    if store.path("analysis").is_file():
        with closing(store.read(store.path("analysis"))) as c:
            for n, closed, raw in c.execute(
                "select number,stamp,doc from cycles order by number"
            ):
                row = json.loads(raw)
                result.append(
                    dict(
                        number=n,
                        checks=batch_checks(n, row["digest"]),
                        closed=date(closed),
                        digest=checksum(row.get("digest")),
                        **numbers(
                            row, "baseline candidate wins losses extra skipped paired_p"
                        ),
                    )
                )
    v = read("comparison")
    progress = dict(
        **worker(v),
        **numbers(v, "completed goal skipped waiting"),
        start=date(v.get("start")),
        version=checksum(v.get("version")),
    )
    if v.get("state") == "Closed" and v.get("summary"):
        s = v["summary"]
        progress["final"] = dict(
            **numbers(s, "wins losses p upper95"),
            eligible=s.get("eligible_for_review") is True,
        )
    with closing(store.read(store.DB)) as c:
        total = c.execute("select count(*) from stars").fetchone()[0]
        scanned = c.execute(
            "select count(distinct kic) from screens where trials>0"
        ).fetchone()[0]
        tess = c.execute(
            "select checked,detail,error from fresh_status where feed='TICA'"
        ).fetchone()
    t = {}
    if tess:
        info = json.loads(tess[1] or "{}")
        t = dict(
            **worker(dict(state=info.get("phase"), stamp=tess[0])),
            **numbers(
                info,
                "sector matched detectors remaining allowance pending_photometry failures",
            ),
            next=date(info.get("next_credit")),
            error=bool(tess[2]),
        )
    sizes = {
        name: store.path(name).stat().st_size if store.path(name).exists() else 0
        for name in store.LIMITS
    }
    sizes["tica"] = sum(
        p.stat().st_size for p in (DATA / "tica").glob("*") if p.is_file()
    )
    ctx = read("context")
    return dict(
        batches=result,
        comparison=progress,
        total=total,
        scanned=scanned,
        tess=t,
        sizes=sizes,
        context=dict(
            **worker(ctx),
            **numbers(
                ctx, "curves k2 packets pairs tracks linked events aliases skipped"
            ),
        ),
        analysis=worker(read("analysis")),
        kepler=worker(read("kepler")),
        k2=worker(read("k2")),
    )


def snapshot(now):
    try:
        return ledger(int(now // 60))
    except (ValueError, OSError, sqlite3.Error):
        return None


def sources(index, kind, key, item):
    """Join prior checks at read time. A coordinate association cannot establish identity."""
    for hit in item.get("sky", []):
        lane, _, target = hit["target"].partition(" ")
        record = index.execute(
            "select digest,stamp,summary from lab_result where lane=? and target=? order by stamp desc limit 1",
            (lane, target),
        ).fetchone()
        if not record or not checksum(record[0]):
            continue
        try:
            lab = fb.read(DATA / "lab" / (record[0] + ".json"))["evidence"]
        except (ValueError, OSError, KeyError):
            continue
        prior = lab.get("prior") or {}
        hit.update(
            digest=record[0],
            stamp=record[1],
            summary=record[2],
            simbad=prior.get("simbad") or [],
            radius=prior.get("radius_arcsec"),
        )
    if kind == "kepler":
        record = index.execute(
            "select doc from lab_crosscheck where kic=?", (key,)
        ).fetchone()
        if record:
            item["crosscheck"] = json.loads(record[0])


def findings():
    """Private read-only evidence. No open comparison, sealed host or outreach records."""
    if not store.path("context").exists():
        return []
    out = []
    with (
        closing(store.read(store.path("context"))) as c,
        closing(store.read(store.DB)) as index,
    ):
        for kind in ("track", "pair", "association", "kepler", "k2"):
            for key, stamp, h, doc, v in c.execute(
                """select k,stamp,digest,doc,version from findings
               where kind=? order by score desc,stamp desc limit 10""",
                (kind,),
            ):
                item = json.loads(doc)
                if "skip" in item:
                    continue
                sources(index, kind, key, item)
                for ev in item.get("events", []):
                    window = max(0.041, ev["width"] / 2)
                    ev["concurrent"] = c.execute(
                        """select count(distinct k) from epochs where
                         kind=? and k!=? and day between ? and ? and sign=?""",
                        (
                            kind,
                            key,
                            ev["day"] - window,
                            ev["day"] + window,
                            1 if ev["contrast"] > 0 else -1,
                        ),
                    ).fetchone()[0]
                out.append(
                    dict(
                        kind=kind,
                        key=key,
                        stamp=stamp,
                        digest=h,
                        record=item,
                        version=v,
                    )
                )
    return out
