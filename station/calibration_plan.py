"""Read-only resolution and future observing capacity. No selection or promotion."""

from datetime import datetime, timezone
import json
import math

SLOTS = 8


def phase_count(period, hours):
    """One forecast plus controls, each using 2.6 event durations of support."""
    if not (
        math.isfinite(period) and period > 0 and math.isfinite(hours) and hours > 0
    ):
        raise ValueError("Invalid forecast geometry")
    return min(SLOTS, math.floor(period / (2.6 * hours / 24)))


def minimum_blocks(slots, field_budget):
    """Each independent block contributes one rank. Keep the ten-night minimum."""
    if slots < 2:
        return None
    n = 10
    if not 0 < field_budget < 1:
        raise ValueError("Invalid field budget")
    # Demand resolution after removing the best (possibly contaminated) block.
    while 1 / slots ** (n - 1) > field_budget:
        n += 1
    return n


def time_slots(plan, now):
    """Optimistic geometry alone, with the same precision and spacing as replication."""
    fit = plan["fit"]
    if not fit.get("fit") or not plan.get("covariance"):
        return 0
    duration = fit["hours"]
    last = None
    count = 0
    for w in sorted(plan["windows"], key=lambda x: x["bkjd"]):
        if datetime.fromisoformat(w["time"]) <= now:
            continue
        if w["sigma_min"] is None or not 0 <= 3 * w["sigma_min"] <= 20 * duration:
            continue
        if last is None or w["bkjd"] - last >= max(1, 5 * duration / 24):
            last = w["bkjd"]
            count += 1
    return count


def summary(c, *, stars=None, tests=None):
    """Pass the current metrics snapshot when available. Otherwise read that DB only."""
    import metrics

    if (stars is None) != (tests is None):
        raise ValueError("Supply both survey size and tests from the same snapshot")
    if stars is None:
        stars = c.execute("SELECT count(*) FROM screens WHERE trials>0").fetchone()[0]
        tests = metrics.multiplicity(c, stars) if stars else {}
    if not 0 <= len(tests) <= stars:
        raise ValueError("Inconsistent snapshot")
    resolution = metrics.resolution(stars, tests) or {}
    # A one-shot reference at rank one, never an extra testing allowance.
    field_budget = (
        0.05 / (stars * math.fsum(1 / i for i in range(1, stars + 1)))
        if stars
        else None
    )
    now = datetime.now(timezone.utc)
    review_hosts = sparse = clocks = capacity = 0
    opportunities = []
    seen = set()
    for k, raw, plan in c.execute("""
        SELECT s.kic,s.doc,
               (SELECT p.doc FROM predictions p WHERE p.kic=s.kic
                ORDER BY p.stamp DESC,p.rowid DESC LIMIT 1)
        FROM statistics s JOIN records r ON s.id=r.id
        WHERE r.source='kepler' AND r.review=1
        ORDER BY s.stamp DESC,s.rowid DESC"""):
        if k in seen:
            continue
        seen.add(k)
        review_hosts += 1
        e = json.loads(raw)
        if (
            not all(e.get(field) for field in ("period", "hours"))
            or e.get("epoch") is None
        ):
            continue
        a = tests.get(k)
        rare = bool(
            a
            and a["resolution_limited"]
            and a["null_n"] >= 100
            and not a["exceedances"]
            and any(abs(e["period"] / p - 1) < 0.0002 for p in a["periods"])
        )
        sparse += rare
        if not plan or not field_budget:
            continue
        doc = json.loads(plan)
        fit = doc["fit"]
        if str(doc["kic"]) != str(k) or not metrics.same_signal(e, fit):
            continue
        needed = minimum_blocks(phase_count(fit["period"], fit["hours"]), field_budget)
        if needed is None:
            continue
        count = time_slots(doc, now)
        clocks += int(count > 0)
        if count >= needed:
            capacity += 1
            if rare:
                opportunities.append(dict(kic=k, available=count, minimum=needed))
    return dict(
        stars=stars,
        scored=len(tests),
        first_rank_min=resolution.get("first_rank_min"),
        last_rank_min=resolution.get("last_rank_min"),
        best_null_n=resolution.get("best_null_n"),
        resolution_limited=resolution.get("limited", 0),
        review_hosts=review_hosts,
        zero_exceedance=sparse,
        block_rank=dict(
            slots_per_block=SLOTS,
            min_blocks=minimum_blocks(SLOTS, field_budget) if field_budget else None,
            field_budget=field_budget,
            clock_capacity=capacity,
            clocks=clocks,
            zero_exceedance_capacity=len(opportunities),
            opportunities=opportunities,
            scope="Timing upper bound. No coverage, independence or localization inferred.",
        ),
        promoted=False,
    )


if __name__ == "__main__":
    from contextlib import closing
    import sqlite3
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from common import DB

    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as connection:
        connection.execute("BEGIN")
        print(json.dumps(summary(connection), indent=2, allow_nan=False))
