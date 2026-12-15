"""Independent standard-library reduction from scientific predictions and open key."""

from math import hypot
from collections import defaultdict, Counter


def analyze(p, h, budget):
    arms = ("circle", "east", "ensemble", "physics")
    pred = p["pred"]
    if set(pred) != set(h["truth"]):
        raise ValueError("different cases")
    stats = defaultdict(lambda: defaultdict(Counter))
    pairs = defaultdict(Counter)
    for key, b in h["truth"].items():
        g = b["kind"]
        f = b["field"]
        marks = {}
        for m in arms:
            u = pred[key][m]
            passed = u["accept"]
            z = u["offset"]
            dist = (
                max(hypot(a - z[0], c - z[1]) for a, c in b["track"])
                if z and b["track"]
                else None
            )
            success = bool(passed and dist is not None and dist <= 3.0)
            marks[m] = success
            for group in ["all", g, f + "_" + g, g + "_" + str(b["level"])]:
                s = stats[group][m]
                s["cases"] += 1
                s["valid_paths"] += u["valid"]
                s["planted"] += bool(b["level"])
                s["blank"] += not b["level"]
                s["blank_hit"] += bool(not b["level"] and passed)
                s["recovered"] += success
                s["wrong"] += bool(passed and b["level"] and not success)
        for m in arms[:-1]:
            if g == "catalog":
                pairs[m]["won"] += marks["physics"] and not marks[m]
                pairs[m]["lost"] += marks[m] and not marks["physics"]
    counts = h["counts"]
    gates = dict(
        complete=len(counts) == 5 and all(v["selected"] == 120 for v in counts.values())
    )
    for m in arms[:2]:

        def delta(group):
            return stats[group]["physics"]["recovered"] - stats[group][m]["recovered"]

        gates[m + "_catalog"] = delta("catalog") >= 10 and all(
            delta(f + "_catalog") > 0 for f in counts
        )
        gates[m + "_faint"] = delta("catalog_2.5") + delta("catalog_3.5") > 0
        gates[m + "_slow"] = delta("circular") >= -1
        gates[m + "_false"] = all(
            stats["all"]["physics"][k] <= stats["all"][m][k]
            for k in ["wrong", "blank_hit"]
        )
        gates[m + "_cpu_yield"] = (
            stats["catalog"]["physics"]["recovered"] / p["seconds"]["physics"]
            >= stats["catalog"][m]["recovered"] / p["seconds"][m]
        )
    return dict(
        groups=stats,
        totals=stats["all"],
        gates=gates,
        pairs=pairs,
        simulation_pass=all(gates.values()),
        eligible_for_promotion=False,
        paths_per_arm=len(pred) * budget,
        per_cpu_second={k: len(pred) / v for k, v in p["seconds"].items()},
    )
