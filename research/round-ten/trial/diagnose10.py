"""Post-reveal descriptions of the remaining control alerts. No discovery votes."""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "round-eight/joint")]
import model
from diagnose import original

# isort: split
from frozen import sha
from record10 import digest, load, report, require, seal


def diagnostics(folder):
    model.DT = 1560 / 86400
    require(report(HERE) == load(HERE / "result.json"), "different ledger")
    pred = load(folder / "predictions.json")
    cases = load(folder / "cases.json")
    lock = load(HERE / "lock.json")
    require(
        digest(cases) == lock["cases"] and seal(lock, pred) == load(HERE / "seal.json"),
        "different inputs",
    )
    counts = Counter()
    for line in (HERE / "decisions.jsonl").read_text().splitlines():
        (_, _, truth, tags), _ = json.loads(line)

        def chosen(k):
            pair, keep, _ = pred[k]
            return pair if keep else []

        single, untouched, binary = map(chosen, tags[1:])
        if not any((single, untouched, binary)):
            continue
        counts["review_hosts"] += 1
        p = truth[0][0]
        if single and binary:
            counts["single_and_binary"] += 1
            agree = all(
                abs(a[0] / b[0] - 1) <= 0.001
                for a, b in zip(sorted(single), sorted(binary), strict=True)
            )
            counts["two_periods_agree"] += int(agree)
        if binary:
            counts["binary_with_half_primary"] += int(
                any(abs(2 * x[0] / p - 1) <= 0.001 for x in binary)
            )
        if not single:
            continue
        match = [abs(row[0] / p - 1) <= 0.001 for row in single]
        if sum(match) != 1:
            continue
        counts["single_with_primary"] += 1
        other = single[match.index(False)]
        counts["low_order_alias"] += int(
            any(abs(other[0] / p / r - 1) <= 0.001 for r in [1 / 3, 0.5, 2.0, 3.0])
        )
        path = folder / "inputs" / (tags[2] + ".npz")
        require(sha(path.read_bytes()) == cases[tags[2]], "different original flux")
        with np.load(path, allow_pickle=False) as doc:
            flags = original(doc["t"], doc["y"], other)
        counts.update({k: int(v) for k, v in flags.items()})
    return counts


if __name__ == "__main__":
    print(json.dumps(diagnostics(Path(sys.argv[1])), sort_keys=True, indent=2))
