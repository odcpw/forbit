"""Joint diagnostics on current Kepler refits. No ranking, verdicts or writes."""

import json
import math
import re
import sqlite3
import sys
import time
from collections import Counter, defaultdict
from contextlib import closing
from datetime import datetime
from itertools import combinations
from statistics import median

import numpy as np
from scipy.stats import rankdata

# Script mode with Python -I does not add the directory to sys.path.
if __name__ == "__main__":
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parent))

import coincidence
from common import DATA, DB, HERE, RUNS, fb, sha


def reviewed(c):
    """One current refit per KIC, in the same order as coincidence.signals."""
    rows = {}
    for k, key, raw, ra, dec in c.execute(
        """select s.kic,s.id,s.doc,r.ra,r.dec from statistics s join records r using(id)
           where r.source='kepler' and r.review=1 order by s.stamp, s.id"""
    ):
        d = json.loads(raw)
        if not re.fullmatch("[0-9a-f]{64}", key) or d["run"] != key:
            raise ValueError("Review run mismatch")
        rows[k] = {
            "kic": k,
            "id": key,
            "ra": ra,
            "dec": dec,
            "period": d["period"],
            "epoch": d["epoch"],
            "hours": d["hours"],
        }
    for k, row in rows.items():
        # fb.read verifies the complete content hash against the filename.
        r = fb.read(RUNS / (row["id"] + ".json"))["result"]
        if (
            str(r["kic"]) != k
            or r["mode"] != "observed"
            or any(row[z] != r[z] for z in ("epoch", "period", "hours", "ra", "dec"))
            or not (0 < row["period"] and 0 < row["hours"])
        ):
            raise ValueError("Clock or host changed for KIC " + k)
        events = r["events"]
        seen = set()
        for v in events:
            n = v["cycle"]
            expected = row["epoch"] + n * row["period"]
            if n in seen or not abs(v["bkjd"] - expected) <= 1e-6:
                raise ValueError("Inconsistent event series for KIC " + k)
            seen.add(n)
        stamp = str(r.get("original_target") or "").strip()
        row["stamp"] = str(int(stamp)) if stamp.isdigit() and int(stamp) > 0 else None
        row["events"] = sorted(events, key=lambda v: v["bkjd"])
    return rows


def graph(rows):
    """Reproduce the reviewed subset, never bridge reviews through screen-only peaks."""
    edges = {}
    for a, b in combinations(sorted(rows), 2):
        left, right = rows[a], rows[b]
        x = coincidence.alignment(left, right)
        if not x:
            continue
        ra, dec, rb, db = map(
            math.radians, (left["ra"], left["dec"], right["ra"], right["dec"])
        )
        s = math.hypot(
            math.sin((dec - db) / 2),
            math.sqrt(math.cos(dec) * math.cos(db)) * math.sin((ra - rb) / 2),
        )
        if s <= math.sin(math.radians(0.5)):
            edges[a, b] = dict(
                x, arcsec=round(math.degrees(2 * math.asin(s)) * 3600, 1)
            )
    return edges


def cached_graph(rows, expected):
    """Use cached timing links only when the full reviewed subgraph still agrees."""
    doc = json.loads((DATA / "coincidence.json").read_bytes())
    age = time.time() - datetime.fromisoformat(doc["stamp"]).timestamp()
    if not 0 <= age <= 3600 or doc["source"] != sha(HERE / "coincidence.py"):
        raise ValueError("Timing scan expired or code changed")
    if doc["catalog"]["reviewed"] != len(rows):
        raise ValueError("Review roster changed since timing scan")
    cached = {}
    for m in doc["matches"]:
        if not (m["a"]["review"] and m["b"]["review"]):
            continue
        for r in (m["a"], m["b"]):
            selected = rows.get(r["kic"])
            if (
                not selected
                or r["kind"] != "refit"
                or any(
                    r[f] != selected[f]
                    for f in ("id", "period", "epoch", "hours", "ra", "dec")
                )
            ):
                raise ValueError("Timing scan points to an older refit")
        pair = tuple(sorted([m["a"]["kic"], m["b"]["kic"]]))
        if pair in cached:
            raise ValueError("Repeated timing link")
        cached[pair] = {
            k: m[k] for k in ("ratio", "minutes", "tolerance", "predicted", "arcsec")
        }
    if cached != expected:
        raise ValueError("Timing links changed")
    return cached, doc["stamp"]


def components(edges):
    neighbors = defaultdict(set)
    for a, b in edges:
        neighbors[a].add(b)
        neighbors[b].add(a)
    unseen = set(neighbors)
    while unseen:
        pending = [min(unseen)]
        group = set()
        while pending:
            k = pending.pop()
            if k not in group:
                group.add(k)
                pending.extend(neighbors[k] - group)
        unseen -= group
        yield sorted(group)


def pairs(a, b, tolerance):
    """One-to-one observed opportunities only. Timing windows are predictions."""

    def usable(seq):
        return [r for r in seq if r["depth_ppm"] is not None and r["quarter"] > 0]

    left, right = usable(a), usable(b)
    i = j = 0
    while i < len(left) and j < len(right):
        x, y = left[i], right[j]
        delta = x["bkjd"] - y["bkjd"]
        # alignment() limits tolerance to 10% of the shorter period.
        if abs(delta) <= tolerance:
            if x["quarter"] == y["quarter"]:
                yield x, y
            i += 1
            j += 1
        elif delta < 0:
            i += 1
        else:
            j += 1


def association(blocks, field):
    """Give each usable quarter one vote. Keep the same observations for both lags."""
    scores = []
    for q, block in sorted(blocks.items()):
        vals = [
            (x[field], y[field])
            for x, y in block
            if x[field] is not None and y[field] is not None
        ]
        if len(vals) < 8:
            continue
        ranks = rankdata(np.asarray(vals), axis=0)
        centered = ranks - ranks.mean(axis=0)
        norm = np.linalg.norm(centered, axis=0)
        if min(norm) <= 0:
            continue
        x, y = (centered / norm).T
        scores.append(
            (q, float(x @ y), float(x @ (np.roll(y, 1) + np.roll(y, -1)) / 2))
        )

    def mid(values):
        return round(median(values), 3) if values else None

    return {
        "quarters": len(scores),
        "rho": mid([r for _, r, _ in scores]),
        "shift_rho": mid([s for _, _, s in scores]),
        "above_shift": sum(r > s for _, r, s in scores),
        "orientations": len({q % 4 for q, _, _ in scores}),
    }


def unmatched(row, other):
    # Test rational aliases only on windows wholly outside the other clock.
    # A data gap on the other star does not qualify a predicted coincidence.
    outside = (row["hours"] + other["hours"]) / 48 + 0.02044
    v = [
        e["depth_ppm"]
        for e in row["events"]
        if e["quarter"] > 0
        and e["depth_ppm"] is not None
        and abs(math.remainder(e["bkjd"] - other["epoch"], other["period"])) > outside
    ]
    return {"windows": len(v), "median_ppm": round(median(v), 2) if v else None}


def inspect(a, b, entry, incidence):
    blocks = defaultdict(list)
    observed = list(pairs(a["events"], b["events"], entry["tolerance"] / 1440))
    for x, y in observed:
        blocks[x["quarter"]].append((x, y))
        incidence[a["kic"], x["cycle"]] += 1
        incidence[b["kic"], y["cycle"]] += 1
    main = association(blocks, "depth_ppm")
    sap = association(blocks, "sap_ppm")
    stamps = (a["stamp"], b["stamp"])
    result = dict(
        a=a["kic"],
        b=b["kic"],
        **entry,
        same_stamp=stamps[0] == stamps[1] if all(stamps) else None,
        windows=len(observed),
        both_dimmer=sum(x["depth_ppm"] > 0 and y["depth_ppm"] > 0 for x, y in observed),
        **main,
        sap_rho=sap["rho"],
        sap_shift_rho=sap["shift_rho"],
        sap_quarters=sap["quarters"],
    )
    if entry["ratio"] != "1:1":
        result["alias"] = {
            r["kic"]: dict(
                matched_ppm=round(median(x[i]["depth_ppm"] for x in observed), 2)
                if observed
                else None,
                **unmatched(r, other),
            )
            for i, (r, other) in enumerate(((a, b), (b, a)))
        }
    return result


def group(rows, links, members):
    # A single event on A can pair with B, C and D. Count that host
    # opportunity once before interpreting any group-level totals.
    incidence = Counter()
    edges = [
        inspect(rows[a], rows[b], links[a, b], incidence)
        for a, b in combinations(members, 2)
        if (a, b) in links
    ]
    periods = [rows[k]["period"] for k in members]
    shared = sum(e["same_stamp"] is True for e in edges)
    indirect = math.comb(len(members), 2) - len(edges)
    checks = []
    if shared:
        checks.append(
            "Refit both positions in the original Kepler pixels to test light leakage."
        )
    if any(e["same_stamp"] is False for e in edges):
        checks.append(
            "Compare detector channels and quarterly rotations for a common artifact."
        )
    if any("alias" in e for e in edges):
        checks.append("Check dips that fall outside the other star’s predicted events.")
    if any(e["quarters"] < 2 for e in edges):
        checks.append(
            "Some links lack two informative quarters. Seek another observation."
        )
    checks.append("Test separate clocks on unused, spatially resolved observations.")
    return {
        "members": members,
        "period_days": [min(periods), max(periods)],
        "direct_pairs": len(edges),
        "indirect_pairs": indirect,
        "same_stamp_pairs": shared,
        "paired_windows": sum(e["windows"] for e in edges),
        "distinct_host_windows": len(incidence),
        "reused_host_windows": sum(n > 1 for n in incidence.values()),
        "original_targets": {k: rows[k]["stamp"] for k in members},
        "checks": checks,
        "runs": {k: rows[k]["id"] for k in members},
        "edges": edges,
    }


def summary(c):
    try:
        rows = reviewed(c)
        if not rows:
            raise ValueError("No reviewed Kepler refits")
        links = graph(rows)
        stamp = reason = None
        try:
            links, stamp = cached_graph(rows, links)
        except (OSError, KeyError, ValueError, TypeError, OverflowError) as e:
            reason = str(e) if type(e) is ValueError else "Timing scan unavailable"
        groups = [group(rows, links, m) for m in components(links)]
        groups.sort(key=lambda g: (-len(g["members"]), g["members"]))
        return {
            "state": "recomputed" if reason else "current",
            "reason": reason,
            "snapshot": stamp,
            "reviewed": len(rows),
            "linked": sum(len(g["members"]) for g in groups),
            "direct_pairs": len(links),
            "groups": groups,
            "roster": fb.identity({k: v["id"] for k, v in rows.items()}),
            "software": {
                name: sha(HERE / name)
                for name in ("coincidence.py", "related_signals.py")
            },
            "promoted": False,
        }
    except (
        OSError,
        sqlite3.Error,
        KeyError,
        ValueError,
        TypeError,
        OverflowError,
    ) as e:
        return {
            "state": "incomplete",
            "reason": str(e)
            if type(e) is ValueError
            else "Current review evidence unavailable",
            "reviewed": None,
            "linked": None,
            "direct_pairs": None,
            "groups": [],
            "promoted": False,
        }


if __name__ == "__main__":
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as c:
        report = summary(c)
    if "--compact" in sys.argv:
        for g in report["groups"]:
            for k in ("runs", "checks", "edges", "original_targets"):
                del g[k]
    print(json.dumps(report, allow_nan=False, indent=2))
    if report["state"] == "incomplete":
        raise SystemExit(1)
