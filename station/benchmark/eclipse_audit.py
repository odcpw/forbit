"""Re-evaluate only accepted development cases from the pinned CPU replay kit."""

from collections import Counter, defaultdict
from pathlib import Path
import json
import argparse
import sys


def audit(kit, cache, comparison):
    sys.path[:0] = [str(kit.resolve()), str(Path(__file__).resolve().parents[1])]
    import replay
    import eclipse_review

    replay.verify()
    if replay.ROOT != kit.resolve():
        raise ValueError("Wrong replay kit")
    rows = {
        row["kepid"]: row
        for row in replay.read("panel.json")
        if row["split"] == "development" and "excluded" not in row
    }
    report = json.loads(comparison.read_bytes())
    if (
        not report["complete"]
        or len(report["results"]) != len(rows)
        or set(rows) != {r["kepid"] for r in report["results"]}
    ):
        raise ValueError("Require exactly the development roster")
    counts = defaultdict(Counter)
    for r in report["results"]:
        item = rows[r["kepid"]]
        passed = {k: v["fit"] for k, v in r["cases"].items() if v["passed"]}
        for k in r["cases"]:
            counts[k]["total"] += 1
        if not passed:
            continue
        a = replay.run.read(item, cache, offline=True)
        for kind, curve, _ in replay.run.cases(item, a):
            if kind in passed:
                result = eclipse_review.check(curve, passed.pop(kind))
                counts[kind][result["state"]] += 1
        if passed:
            raise ValueError("Unexpected case")
    return counts


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("kit", "cache", "comparison"):
        ap.add_argument(key, type=Path)
    args = ap.parse_args()
    print(json.dumps(audit(**vars(args)), indent=2))
