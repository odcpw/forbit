"""Adjudication only after the CUDA predictions are sealed."""

import json
import math
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path[:0] = [str(HERE), str(BASE / "round-six/transit")]
from acquire import CAMPAIGNS, load, require, sha
from design import PER_RUN, check, plan
from validate import digest


def sources():
    paths = [
        HERE / n
        for n in ("acquire.py", "trial.py", "outcome.py", "search.py", "Protocol.md")
    ]
    paths.extend(BASE / "round-six/transit" / n for n in ("design.py", "validate.py"))
    paths.extend(
        BASE / "round-three/blind" / n
        for n in ("recurrence.py", "estimator.py", "population.py")
    )
    paths.append(BASE / "round-four/adaptive/standalone.py")
    paths.extend(BASE.parent / "station" / n for n in ("gpu.py", "fold.cu"))
    return {str(p.relative_to(BASE.parent)): sha(p.read_bytes()) for p in paths}


def commitment(results):
    return digest({k: [v["votes"], digest(v["clocks"])] for k, v in results.items()})


def matched(fitted, truth):
    p, h, _ = fitted
    q, e, w = truth
    target = e + q * round((37.5 - e) / q)
    return abs(p / q - 1) <= 0.001 and abs(math.remainder(target - h, p)) <= w / 2


def assignment(clocks, truth):
    if not clocks:
        return "miss"
    require(
        len(clocks) == 2
        and all(
            len(x) == 3 and all(math.isfinite(v) for v in x) and x[0] > 0
            for x in clocks
        ),
        "invalid prediction",
    )
    if any(
        all(matched(x, y) for x, y in zip(order, truth, strict=True))
        for order in (clocks, clocks[::-1])
    ):
        return "hit"
    if any(
        abs(x[0] / (f * y[0]) - 1) <= 0.001
        for x in clocks
        for y in truth
        for f in (0.5, 2.0)
    ):
        return "possible_alias"
    return "other"


def release(work):
    # Publish the synthetic truth and relative clocks for planted pairs only.
    folder = work / "anonymous"
    lock = load(folder / "lock.json")
    seal = load(folder / "sealed.json")
    pred = load(folder / "predictions.json")
    require(
        seal["lock"] == digest(lock)
        and sources() == lock["sources"]
        and commitment(pred) == seal["predictions"],
        "broken decision commitment",
    )
    cases = load(folder / "cases.json")
    require(set(pred) == set(cases) and digest(cases) == lock["cases"], "missing scene")
    labels = load(work / "labels.json")
    require(digest(labels) == lock["labels"], "key changed")
    with (folder / "pairs.jsonl").open("x") as f:
        for row in labels:
            packet = []
            for j, k in enumerate(row[-1]):
                r = pred[k]
                packet.append(
                    [r["votes"], r["clocks"] if j == 0 else digest(r["clocks"])]
                )
            f.write(
                json.dumps([row, packet], separators=(",", ":"), allow_nan=False) + "\n"
            )
    data = evaluate(folder)
    with (folder / "result.json").open("x") as f:
        f.write(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(data["omit"]["none"], indent=2))
    print("All checks passed", data["passed"])


def evaluate(folder):
    lock = load(folder / "lock.json")
    seal = load(folder / "sealed.json")
    require(
        seal["lock"] == digest(lock)
        and lock["sources"] == sources()
        and plan()["joint_floor"] >= 0.9,
        "wrong test",
    )
    records = {c: Counter() for c in CAMPAIGNS}
    tags = {}
    labels = []
    for line in (folder / "pairs.jsonl").read_text().splitlines():
        row, packet = json.loads(line)
        labels.append(row)
        campaign, arm, truth, tokens = row
        require(
            campaign in CAMPAIGNS
            and arm in ("two", "near", "free")
            and len(tokens) == 4,
            "unknown arm",
        )
        for j, (tag, (bits, val)) in enumerate(zip(tokens, packet, strict=True)):
            require(
                tag not in tags and bits in ("00", "01", "10", "11"),
                "invalid or repeated vote",
            )
            tags[tag] = [bits, val if j else digest(val)]
        status = assignment(packet[0][1], truth)
        require((status == "miss") == (packet[0][0] == "00"), "missing clocks")
        counts = records[campaign]
        counts["hosts"] += 1
        counts[arm] += 1
        clean = []
        for i, m in enumerate(("separated", "guarded")):
            alerts = [int(x[0][i]) for x in packet]
            for item, value in zip(
                ("pairs", "single", "untouched", "binary"), alerts, strict=True
            ):
                counts[f"{m}_{item}"] += value
            false = any(alerts[1:])
            good = bool(alerts[0] and status == "hit")
            counts[m + "_control_hosts"] += int(false)
            counts[m + "_correct"] += int(good)
            counts[m + "_wrong"] += int(alerts[0] and not good)
            counts[m + "_alias"] += int(alerts[0] and status == "possible_alias")
            clean.append(good and not false)
            counts[m + "_clean"] += int(clean[-1])
            counts[f"{m}_{arm}"] += int(clean[-1])
        counts["gains"] += int(clean[1] and not clean[0])
        counts["losses"] += int(clean[0] and not clean[1])
    require(
        digest(labels) == lock["labels"] and digest(tags) == seal["predictions"],
        "public ledger changed",
    )
    require(
        all(r["hosts"] == PER_RUN for r in records.values()) and len(tags) == 4200,
        "incomplete cohort",
    )
    tests = {}
    for omit in (None, *CAMPAIGNS):
        s = Counter()
        for c, values in records.items():
            if c != omit:
                s.update(values)
        tests["none" if omit is None else str(omit)] = {
            **s,
            **check(s["hosts"], s["gains"], s["losses"], s["guarded_control_hosts"]),
        }
    for result in tests.values():
        require(
            result.pop("guarded_singles") == result["guarded_control_hosts"],
            "ambiguous control count",
        )
    return {
        "campaigns": {str(k): v for k, v in records.items()},
        "omit": tests,
        "passed": all(r["passed"] for r in tests.values()),
        "production_eligible": False,
    }


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "reveal":
        release(Path(sys.argv[2]))
    else:
        require(
            len(sys.argv) == 1 and evaluate(HERE) == load(HERE / "result.json"),
            "result mismatch",
        )
        print(
            "Verified hidden-clock challenge, 4,200 ballots and seven campaign omissions."
        )
