"""Public vote ledger and predeclared clean-recovery and control checks."""

import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from collect import CAMPAIGNS, PRIOR

# isort: split
import outcome as previous
from acquire import load, require, save, sha
from design import check, plan
from outcome import assignment, digest

EMPTY = digest([])
NAMES = ("separated", "joint")


def sources():
    paths = [
        HERE / x
        for x in (
            "collect.py",
            "cohort.py",
            "used.py",
            "custodian.py",
            "detector.py",
            "model.py",
            "record.py",
            "Protocol.md",
        )
    ]
    paths.append(PRIOR / "lock.json")
    return {
        **previous.sources(),
        **{str(p.relative_to(HERE.parents[2])): sha(p.read_bytes()) for p in paths},
    }


def evaluate(folder):
    lock = load(folder / "lock.json")
    seal = load(folder / "sealed.json")
    require(
        lock["sources"] == sources()
        and seal["lock"] == digest(lock)
        and plan()["joint_floor"] >= 0.9,
        "lock drift",
    )
    require(
        lock["admission"]["entered"] == {str(c): 150 for c in CAMPAIGNS},
        "bad admission",
    )
    labels = []
    predictions = {}
    groups = {c: Counter() for c in CAMPAIGNS}
    for line in (folder / "pairs.jsonl").read_text().splitlines():
        label, clocks, controls = json.loads(line)
        campaign, kind, truth, tags = label
        require(
            campaign in groups
            and kind in ("free", "near", "two")
            and len(tags) == 4
            and len(controls) == 3
            and len(truth) == 2,
            "invalid assignment",
        )
        labels.append(label)
        for key, row in zip(
            tags, [[digest(x) for x in clocks], *controls], strict=True
        ):
            require(
                re.fullmatch("[a-f0-9]{32}", key)
                and key not in predictions
                and len(row) == 2
                and all(re.fullmatch("[a-f0-9]{64}", d) for d in row),
                "invalid decisions",
            )
            predictions[key] = row
        stats = groups[campaign]
        stats["hosts"] += 1
        stats[kind] += 1
        clean = []
        for i, name in enumerate(NAMES):
            status = assignment(clocks[i], truth)
            flags = [x[i] != EMPTY for x in controls]
            for flag, role in zip(
                flags, ("single", "untouched", "binary"), strict=True
            ):
                stats[name + "_" + role] += int(flag)
            good = status == "hit"
            stats[name + "_correct"] += int(good)
            stats[name + "_wrong"] += int(status not in ("miss", "hit"))
            stats[name + "_control_hosts"] += int(any(flags))
            clean.append(good and not any(flags))
            stats[name + "_clean"] += int(clean[-1])
            stats[name + "_" + kind] += int(clean[-1])
        stats["gains"] += int(clean[1] and not clean[0])
        stats["losses"] += int(clean[0] and not clean[1])
    require(
        digest(labels) == lock["labels"] and digest(predictions) == seal["predictions"],
        "changed key or predictions",
    )
    require(
        len(predictions) == 4200 and all(x["hosts"] == 150 for x in groups.values()),
        "incomplete cohort",
    )
    tests = {}
    for omit in (None, *CAMPAIGNS):
        total = Counter()
        for c, v in groups.items():
            if c != omit:
                total.update(v)
        gate = check(
            total["hosts"],
            total["gains"],
            total["losses"],
            total["joint_control_hosts"],
        )
        gate.pop("guarded_singles")
        tests["none" if omit is None else str(omit)] = {**total, **gate}
    return {
        "campaigns": {str(c): v for c, v in groups.items()},
        "omit": tests,
        "passed": all(v["passed"] for v in tests.values()),
        "production_eligible": False,
    }


def open_key(root):
    folder = root / "anonymous"
    require(
        load(folder / "sealed.json") == load(HERE / "sealed.json")
        and load(folder / "lock.json") == load(HERE / "lock.json"),
        "different commitments",
    )
    labels = load(root / "labels.json")
    pred = load(folder / "predictions.json")
    require(
        digest(labels) == load(HERE / "lock.json")["labels"] and len(pred) == 4200,
        "incomplete trial",
    )
    with (folder / "pairs.jsonl").open("x") as out:
        for label in labels:
            tags = label[-1]
            controls = [[digest(x) for x in pred[k]] for k in tags[1:]]
            out.write(
                json.dumps(
                    [label, pred[tags[0]], controls],
                    separators=(",", ":"),
                    allow_nan=False,
                )
                + "\n"
            )
    result = evaluate(folder)
    save(folder / "result.json", result)
    print(result["omit"]["none"], result["passed"])


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "reveal":
        open_key(Path(sys.argv[2]))
    else:
        require(
            len(sys.argv) == 1 and evaluate(HERE) == load(HERE / "result.json"),
            "incorrect results",
        )
        print(
            "Verified 4,200 anonymous joint-search decisions and all campaign checks."
        )
