"""Hindsight upper bounds from sealed visit scores. No new period or light curve."""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import report
from report import LIMIT, load, require


def slots(case):
    decision = report.evaluate(case)
    designs, scores = case["record"]
    first = decision["robust"] == "supported"
    last = first
    if decision["both"]:
        last = designs[1]["robust"]["gap"] >= LIMIT and scores[1]["robust"] > 0
    chosen = (first, last)[decision["changed"]]
    require(chosen == (decision["selected"] == "supported"), "visit rule")
    return first, last, decision["nominal"] == "supported"


def bound(cases, allow_nominal):
    always = possible = forced_other = either_state = 0
    nominal_slots = nominal_right = 0
    for case in cases:
        first, last, nominal = slots(case)
        options = (first, last, nominal) if allow_nominal else (first, last)
        agrees = bool(case["match"] and case["match"][0])
        nominal_slots += nominal
        nominal_right += nominal and agrees
        always += agrees and all(options)
        possible += agrees and any(options)
        forced_other += not agrees and all(options)
        either_state += max(options) != min(options)
    # A label-aware selector can spend one slot on any optional match.
    room = nominal_slots - forced_other
    return {
        "variable": either_state,
        "forced_matches": always,
        "most_matches": possible,
        "forced_other": forced_other,
        "nominal_slots": nominal_slots,
        "nominal_matches": nominal_right,
        "most_at_nominal_capacity": min(room, possible) if room >= always else None,
    }


def run():
    require(report.replay() == load(HERE / "report.json"), "pilot mismatch")
    votes = load(HERE / "votes.json")
    history = [r for r in votes if r["group"] != "controls"]
    control = [r for r in votes if r["group"] == "controls"]
    groups = {"real": [r["cases"][0] for r in history]}
    groups["main"] = [r["cases"][0] for r in history if r["group"] == "main"]
    for i, key in enumerate(("unchanged", "one_dip", "two_dips")):
        groups[key] = [r["cases"][i] for r in control]
    output = {}
    for name, cases in groups.items():
        summary = {"cases": len(cases)}
        if name != "unchanged":
            counts = {k: 0 for k in ("neither", "winner", "rival", "both")}
            for c in cases:
                a, b = c["match"]
                counts[("neither", "winner", "rival", "both")[int(a) + 2 * int(b)]] += 1
            summary["proposals"] = counts
        summary["visits"] = bound(cases, False)
        summary["visits_or_nominal"] = bound(cases, True)
        output[name] = summary
    return output


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, indent=2))
