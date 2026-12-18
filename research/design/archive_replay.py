"""Plan and audit the 942 historical positions without internet or live queue writes."""

import argparse
from collections import Counter
import json
import os
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "station")]
from archive_space import archive_has_room
import experiment as ex

visits, clocks, require = ex.visits, ex.clocks, ex.require
POLICIES = ("first", "legacy", "selected")


def plan_one(item):
    key, first, bank, inventory, checksum = item
    options = clocks.compare([first], bank)[0]
    plan = ex.assign(first, options, inventory)
    return key, dict(checksum=checksum, plan=plan)


def plan_archive(folder, workers):
    # Both instruments share a compressed record. Drop T before dispatch.
    source = (
        (key, curves[0], bank, inventory, checksum)
        for key, curves, bank, inventory, checksum in visits.rows(
            folder / "measurements.sqlite"
        )
    )
    plans = ex.challenge.distinct(list(ex.mapped(plan_one, source, workers)))
    old = (folder / "visits18").read_bytes()
    previous = json.loads((HERE.parent / "joint/development.json").read_bytes())
    require(ex.digest(old) == previous["plan_sha256"], "old decision file changed")
    original = json.loads(old)
    for key, item in plans.items():
        old_item = original.pop(key)
        require(item["checksum"] == old_item["checksum"], "measurements changed")
        before, after = old_item["plan"], item["plan"]
        if before is None:
            require(after is None, "different nominations")
        else:
            require(
                before["selected"] == after["legacy"]
                and before["first"] == after["first"]
                and before["lead"]["period"] == after["period"],
                "legacy selector differs",
            )
    require(not original, "incomplete comparison")
    return plans


def evaluate_one(item):
    key, curves, bank, inventory, plan = item
    first, tess = curves
    options = clocks.compare([first], bank)[0]
    baseline = visits.from_options(first, options, inventory)
    lead, rival = baseline["lead"], baseline["rival"]
    base_rank = ex.rivals.decide(first, None, options)[0][1]
    quality = {}

    def read(sector):
        mask = tess[4] == sector
        visit = ("T", *(v[mask] if v is not None else None for v in tess[1:]))
        t = clocks.prepare(visit)
        w = t.w * (lead["diagnostics"]["K"]["depth"] / 2) ** 2
        sensitivity = min(visits.leverage(t.t, w, lead, r) for r in (None, rival))
        quality[sector] = dict(
            with_informative_samples=bool(sensitivity > 0),
            nominal_three_sigma=bool(2 * sensitivity >= 9),
        )
        return visit

    out = ex.rank(first, options, plan, read)
    out["sensitivity"] = {k: quality[plan[k]] for k in POLICIES}
    out["K_physics"] = base_rank
    return key, out


def replay(folder, plans, workers):
    totals = {p: Counter() for p in POLICIES}
    changes = Counter()
    transitions = {
        p: {
            metric: Counter()
            for metric in ("with_informative_samples", "nominal_three_sigma")
        }
        for p in ("first", "legacy")
    }

    def sources():
        pending = set(plans)
        for key, curves, bank, inventory, checksum in visits.rows(
            folder / "measurements.sqlite"
        ):
            pending.remove(key)
            row = plans[key]
            require(row["checksum"] == checksum, "altered input")
            plan = row["plan"]
            prices = ex.validate(plan, inventory)
            if plan is None:
                continue
            for arm, which in (
                ("early", "first"),
                ("legacy", "legacy"),
                ("combined", "selected"),
            ):
                totals[which]["bytes"] += prices[arm]
            for p in ("first", "legacy"):
                changes[p] += int(plan[p] != plan["selected"])
            yield key, curves, bank, inventory, plan
        require(not pending, "partial replay")

    results = ex.challenge.distinct(list(ex.mapped(evaluate_one, sources(), workers)))
    physical = {}
    for p, arm in zip(POLICIES, ("physics", "legacy", "combined"), strict=True):
        why = Counter()
        delta = Counter()
        for row in results.values():
            why[row["explanations"][arm]] += 1
            gain = row["ranks"][arm] - row["K_physics"]
            delta["raised" if gain > 0 else "lowered" if gain < 0 else "unchanged"] += 1
            for metric, value in row["sensitivity"][p].items():
                totals[p][metric] += int(value)
                if p != "selected":
                    new = row["sensitivity"]["selected"][metric]
                    transitions[p][metric][
                        ("neither", "gain", "loss", "both")[2 * int(value) + int(new)]
                    ] += 1
        physical[p] = dict(strongest=why, relative_to_same_model_without_T=delta)
    previous = json.loads((HERE.parent / "joint/development.json").read_bytes())
    require(
        totals["first"] == previous["retrieval"]["first"]
        and totals["legacy"] == previous["retrieval"]["selected"],
        "failed reproduction of earlier comparison",
    )
    return results, dict(
        positions=len(plans),
        nominees=len(results),
        changed_sectors_vs=changes,
        costs_and_sensitivity=totals,
        selected_vs=transitions,
        physical=physical,
        historical=True,
        promoted=False,
        private_results_sha256=ex.digest(ex.encode(results)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["plan", "replay"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = parser.parse_args()
    os.umask(0o077)
    root = args.root.resolve(strict=True)
    folder = root / "station/joint"
    dest = folder / "design18"
    if not archive_has_room(root, bulk=True):
        raise SystemExit("archive pressure")
    dest.mkdir(exist_ok=True)
    path = dest / "archive-plans.json"
    if args.action == "plan":
        plans = plan_archive(folder, args.workers)
        if not archive_has_room(root, bulk=True):
            raise SystemExit("archive pressure")
        ex.write(path, ex.encode(plans), "archive-plans")
    else:
        result, summary = replay(folder, ex.bind(path, "archive-plans"), args.workers)
        if not archive_has_room(root, bulk=True):
            raise SystemExit("archive pressure")
        raw = ex.encode(result)
        output = dest / "decisions.json"
        if output.exists():
            require(output.read_bytes() == raw, "different replay")
        else:
            require(len(raw) < 16 * 2**20, "storage limit")
            with output.open("xb") as f:
                f.write(raw)
        print(json.dumps(summary, sort_keys=True, indent=2))
