"""Reconcile the masked velocity predictions with the already opened Kepler sample."""

import hashlib
import json
import statistics
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def checked(file, h):
    data = file.read_bytes()
    if hashlib.sha256(data).hexdigest() != h:
        raise ValueError("input changed")
    return data


def near(ratio):
    return abs(ratio - 1) <= 0.001


def compare(scores, labels):
    rows = scores.pop("forecasts")
    voted = []
    for row, (prior, disputed) in zip(rows, labels, strict=True):
        ratio = row["period"] / prior
        match = next(
            (
                k
                for k, v in (("same", 1), ("half", 0.5), ("double", 2))
                if near(ratio / v)
            ),
            "other",
        )
        voted.append(
            {
                "groups": row["groups"],
                "transits": row["n"],
                "period_agreement": match,
                "disputed": disputed,
                "bands": near(row["limited"]),
                "fold_matches": sum(near(pair[0]) for pair in row["refits"]),
                "mae": row["mae"],
            }
        )
    return {**scores, "votes": voted}


def tally(data):
    rows = data["votes"]
    counts = data["counts"]
    if (
        len(rows) != counts["eligible"]
        or sum(v for k, v in counts.items() if k != "matched_counterparts")
        != counts["matched_counterparts"]
    ):
        raise ValueError("inconsistent eligibility")
    support = Counter()
    disputed = Counter()
    band = stable = better = midpoint = 0
    for row in rows:
        if (
            not row["transits"] >= row["groups"] >= 9
            or not 0 <= row["fold_matches"] <= 3
        ):
            raise ValueError("invalid visit summary")
        d, half, double, flat, m, base = row["mae"]
        band += row["bands"]
        stable += row["fold_matches"] == 3
        better += d < min(half, double, flat)
        midpoint += m < base
        if row["bands"] and row["fold_matches"] == 3 and d < min(half, double, flat):
            support[row["period_agreement"]] += 1
            if row["disputed"]:
                disputed[row["period_agreement"]] += 1
    return {
        "hosts": data["hosts"],
        "eligible": len(rows),
        "transits": sum(r["transits"] for r in rows),
        "visit_groups": sum(r["groups"] for r in rows),
        "bands_agree": band,
        "stable_three": stable,
        "separation_wins": better,
        "midpoint_wins": midpoint,
        "median_errors": [
            round(statistics.median(r["mae"][i] for r in rows), 4) for i in range(6)
        ],
        "initial_matches": dict(Counter(r["period_agreement"] for r in rows)),
        "eligible_disputes": sum(r["disputed"] for r in rows),
        "all_disputes": data["disagreements"],
        "supported": dict(support),
        "supported_disputes": dict(disputed),
    }


def main():
    seal = json.loads((HERE / "lock.json").read_bytes())
    for name, digest in seal["source"].items():
        checked(HERE / name, digest)
    if len(sys.argv) == 3:
        a, b = map(Path, sys.argv[1:])
        data = compare(
            json.loads(checked(a, seal["prediction"])),
            json.loads(checked(b, seal["private_inputs"]["periods.json"])),
        )
    elif len(sys.argv) == 1:
        data = tally(json.loads((HERE / "votes.json").read_bytes()))
    else:
        raise ValueError("supply velocity predictions and reference file together")
    print(json.dumps(data, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
