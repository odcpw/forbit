"""Retrospective accounting of gains and losses at the two reported sensitivity cuts."""

from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import visits


def counts(path, plan):
    raw = plan.read_bytes()
    result = json.loads((HERE / "development.json").read_bytes())
    if visits.store.sha(raw) != result["plan_sha256"]:
        raise ValueError("Different visit choices")
    decisions = json.loads(raw)
    outcomes = {
        k: Counter() for k in ("with_informative_samples", "nominal_three_sigma")
    }
    for key, curves, _, _, checksum in visits.rows(path):
        item = decisions.pop(key)
        if item["checksum"] != checksum:
            raise ValueError("Different observations")
        entry = item["plan"]
        if entry is None:
            continue
        t = visits.clocks.prepare(curves[1])
        lead = entry["lead"]
        values = []
        for name in ("first", "selected"):
            mask = t.segment == entry[name]
            w = t.w[mask] * (lead["diagnostics"]["K"]["depth"] / 2) ** 2
            tests = [
                visits.leverage(t.t[mask], w, lead, r) for r in (None, entry["rival"])
            ]
            values.append(np.sqrt(2 * min(tests)))
        for totals, threshold in zip(outcomes.values(), (0.0, 3.0)):
            a, b = [v > 0 if threshold == 0 else v >= threshold for v in values]
            totals[("neither", "gain", "loss", "both")[int(a) * 2 + int(b)]] += 1
    if decisions:
        raise ValueError("Partial replay")
    for metric, totals in outcomes.items():
        for arm, transition in (("first", "loss"), ("selected", "gain")):
            if totals["both"] + totals[transition] != result["retrieval"][arm][metric]:
                raise ValueError("Different marginal counts")
    return outcomes


if __name__ == "__main__":
    print(json.dumps(counts(*map(Path, sys.argv[1:])), sort_keys=True, indent=2))
