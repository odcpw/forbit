"""Audit disjoint forced-choice scenes, paired reductions, and all group omissions."""

import json
import re
import sys
from collections import Counter
from pathlib import Path

from scipy.stats import binom

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(1, str(HERE.parents[1] / "round-nine/trial"))
from common9 import save
from frozen import (
    EMPTY,
    PER_GROUP,
    START,
    N,
    digest,
    floor,
    limits,
    load,
    methods,
    require,
    seal,
)
from results import hit

NAMES = ("joint", "activity", "differential")


def gates(row):
    n = row["hosts"]
    cut = limits(n)
    g = row["joint_controls"] - row["activity_controls"]
    l = row["joint_correct"] - row["activity_correct"]
    k = row["activity_controls"]
    # Only report a nontrivial tail in the range of the Poisson-binomial comparison.
    tails = [
        float(binom.sf(g - 1, n, 0.005)) if g >= n * 0.005 + 1 else 1.0,
        float(binom.cdf(l, n, 0.01)) if l <= n * 0.01 - 1 else 1.0,
        float(binom.cdf(k, n, 0.02)) if k <= n * 0.02 - 1 else 1.0,
    ]
    passed = g >= cut[0] and l <= cut[1] and k <= cut[2]
    require(passed == (max(tails) <= 0.025), "tail check failed")
    return {
        **row,
        "avoided": g,
        "lost": l,
        "bounds": tails,
        "passed": passed,
        "clean_gain_gate": 3 ** row["gains"]
        >= 40 * 2 ** (row["gains"] + row["losses"]),
    }


def report(folder):
    lock = load(folder / "lock.json")
    stamp = load(folder / "seal.json")
    require(
        lock["methods"] == methods()
        and stamp["lock"] == digest(lock)
        and floor() >= 0.9,
        "source or design drift",
    )
    require(
        lock["admission"]["entered"] == {str(c): PER_GROUP for c in START},
        "group drift",
    )
    labels = []
    votes = {}
    groups = {c: Counter() for c in START}
    for line in (folder / "decisions.jsonl").read_text().splitlines():
        label, events = json.loads(line)
        group, kind, truth, tags = label
        labels.append(label)
        require(
            len(tags) == len(events) == 4
            and len(truth) == 2
            and kind in {"free", "near", "two"}
            and group in groups,
            "invalid assignments",
        )
        flags = []
        counts = groups[group]
        counts["hosts"] += 1
        counts[kind] += 1
        for idx, (tag, (pair, tied, free)) in enumerate(zip(tags, events, strict=True)):
            if idx == 0:
                correct = hit(pair, truth)
                pair = digest(pair)
            require(
                re.fullmatch("[0-9a-f]{32}", tag)
                and tag not in votes
                and re.fullmatch("[0-9a-f]{64}", pair),
                "invalid commitment",
            )
            require(
                type(tied) is type(free) is bool
                and (pair != EMPTY or not (tied or free)),
                "non-nested decision",
            )
            votes[tag] = [pair, tied, free]
            flags.append((pair != EMPTY, tied, free))
        clean = []
        for name, (alert, single, natural, binary) in zip(
            NAMES, zip(*flags, strict=True), strict=True
        ):
            controls = single or natural or binary
            good = alert and correct
            clean.append(good and not controls)
            for key, val in (
                ("correct", good),
                ("wrong", alert and not correct),
                ("controls", controls),
                ("clean", clean[-1]),
                ("single", single),
                ("untouched", natural),
                ("binary", binary),
            ):
                counts[name + "_" + key] += int(val)
        counts["gains"] += int(clean[1] and not clean[0])
        counts["losses"] += int(clean[0] and not clean[1])
    require(
        len(votes) == 4 * N
        and all(row["hosts"] == PER_GROUP for row in groups.values()),
        "incomplete",
    )
    require(
        digest(labels) == lock["labels"] and digest(votes) == stamp["votes"],
        "ledger drift",
    )
    runs = {}
    for omit in (None, *START):
        row = Counter()
        for group, counts in groups.items():
            if group != omit:
                row.update(counts)
        runs["none" if omit is None else str(omit)] = gates(row)
    return {
        "groups": {str(k): v for k, v in groups.items()},
        "omit": runs,
        "passed": all(x["passed"] for x in runs.values()),
        "all_clean_gain_gates": all(x["clean_gain_gate"] for x in runs.values()),
        "production_eligible": False,
    }


def reveal(root):
    folder = root / "anonymous"
    lock = load(HERE / "lock.json")
    pred = load(folder / "predictions.json")
    labels = load(root / "labels.json")
    require(
        lock == load(folder / "lock.json")
        and seal(lock, pred) == load(HERE / "seal.json") == load(folder / "seal.json")
        and digest(labels) == lock["labels"],
        "different commitments",
    )
    with (folder / "decisions.jsonl").open("x") as f:
        for label in labels:
            events = []
            for i, tag in enumerate(label[-1]):
                b, a, d = pred[tag]
                events.append([digest(b) if i else b, a, d])
            f.write(
                json.dumps([label, events], allow_nan=False, separators=(",", ":"))
                + "\n"
            )
    result = report(folder)
    save(folder / "result.json", result)
    print(result["omit"]["none"])
    print(
        "All groups",
        result["passed"],
        "Clean superiority",
        result["all_clean_gain_gates"],
    )


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "reveal":
        reveal(Path(sys.argv[2]))
    else:
        require(
            len(sys.argv) == 1 and report(HERE) == load(HERE / "result.json"),
            "different results",
        )
        print("Verified all 4,200 cases, three paths and seven omissions.")
