"""Replay the frozen site choices on planted moving sources and false continuations."""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from coverage_map import ARMS, SEED, SITES, plan, sha, timing

# isort: split
from linkage import DRAWS, GROUPS, grid_state, tracks, training, trial, visit


def output(root):
    fields, records, policy = plan(root, False)
    result = {k: {g: Counter() for g in GROUPS} for k in ARMS}
    totals = {k: Counter() for k in ARMS}
    predictions = []
    comparisons = []
    for i, (field, receipts, item) in enumerate(
        zip(fields, records, policy["assignments"], strict=True)
    ):
        if item is None:
            continue
        visits = [visit(field, j, root, receipts, Counter()) for j in range(3)]
        if not all(visits):
            raise ValueError("site lost during reduction")
        ctx, later = timing(visits[:2], visits[2], field["center"])
        states = grid_state(ctx)
        paths = tracks(ctx, *states)
        paired = {}
        for method, cell in zip(ARMS, item["cells"], strict=True):
            loc = SITES[cell]
            trained = training(states, paths, loc, visits[:2], totals[method])
            stats = {g: Counter() for g in GROUPS + ("matched",)}
            frozen = trial(
                ctx,
                later,
                visits,
                trained,
                loc,
                SEED + 2000 + i,
                False,
                stats,
                totals[method],
            )
            predictions.append([i, method, frozen])
            for g in GROUPS:
                result[method][g].update(stats[g])
            paired[method] = [
                int(stats[g]["orbit_recovered_comparable"]) for g in ["bright", "faint"]
            ]
            del trained
        comparisons.append(paired)
        print("Tested scheduled field", len(comparisons), file=sys.stderr, flush=True)
    if len({x["proposed"] for x in totals.values()}) != 1:
        raise ValueError("unequal search budget")
    return {
        "site_plan": sha((root / "cells.json").read_bytes()),
        "predictions": sha(json.dumps(predictions).encode()),
        "attempted_fields": len(fields),
        "scheduled_fields": len(comparisons),
        "draws_per_field": DRAWS,
        "template_budget": totals,
        "totals": result,
        "bright_faint_by_field": comparisons,
        "production_eligible": False,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    print(json.dumps(output(p.parse_args().root.resolve()), indent=2, sort_keys=True))
