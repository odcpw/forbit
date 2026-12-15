"""Replay the sealed two-stage comparison, including every campaign omission."""

import json
import math
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common9 import digest, load, methods, require, save, seal
from triples import START

# isort: split
from design import check, plan

EMPTY = digest([])
NAMES = ("separated", "joint", "activity", "prediction", "combined")


def hit(clocks, truth):
    if not clocks:
        return False
    require(
        len(clocks) == 2
        and all(
            len(row) == 3
            and all(math.isfinite(x) for x in row)
            and row[0] > 0
            and row[2] > 0
            for row in clocks
        ),
        "invalid train",
    )

    def match(a, b):
        p, h, _ = a
        q, e, w = b
        when = e + q * round((65 - e) / q)
        return abs(p / q - 1) <= 0.001 and abs(math.remainder(when - h, p)) <= w / 2

    return any(
        all(match(a, b) for a, b in zip(order, truth, strict=True))
        for order in (clocks, clocks[::-1])
    )


def evaluate(folder):
    lock = load(folder / "lock.json")
    sealed = load(folder / "sealed.json")
    final = load(folder / "forecast-seal.json")
    require(
        lock["methods"] == methods()
        and sealed["lock"] == digest(lock)
        and final["early"] == digest(sealed),
        "input or method drift",
    )
    require(
        plan()["joint_floor"] >= 0.9
        and lock["admission"]["entered"] == {str(c): 150 for c in START},
        "bad cohort",
    )
    early, late = {}, {}
    labels = []
    by = {c: Counter() for c in START}
    for line in (folder / "pairs.jsonl").read_text().splitlines():
        label, packet = json.loads(line)
        c, arm, truth, tokens = label
        require(
            c in by
            and arm in ("free", "near", "two")
            and len(tokens) == len(packet) == 4
            and len(truth) == 2,
            "bad key",
        )
        labels.append(label)
        counts = by[c]
        counts["hosts"] += 1
        counts[arm] += 1
        flags = []
        for i, (key, (a, b, g, f)) in enumerate(zip(tokens, packet, strict=True)):
            if not i:
                first = hit(a, truth)
                second = hit(b, truth)
                a, b = digest(a), digest(b)
            require(
                re.fullmatch("[0-9a-f]{32}", key)
                and key not in early
                and all(re.fullmatch("[0-9a-f]{64}", x) for x in (a, b)),
                "invalid commitment",
            )
            require(
                type(g) is type(f) is bool and (b != EMPTY or not (g or f)),
                "invalid decision",
            )
            early[key] = [a, b, g]
            late[key] = f
            flags.append((a != EMPTY, b != EMPTY, g, f, g and f))
        clean = []
        for i, name in enumerate(NAMES):
            alerts = [row[i] for row in flags]
            good = alerts[0] and (first if i == 0 else second)
            clean.append(good and not any(alerts[1:]))
            for key, flag in zip(
                ("pairs", "single", "untouched", "binary"), alerts, strict=True
            ):
                counts[f"{name}_{key}"] += int(flag)
            counts[name + "_correct"] += int(good)
            counts[name + "_wrong"] += int(alerts[0] and not good)
            counts[name + "_controls"] += int(any(alerts[1:]))
            counts[name + "_clean"] += int(clean[i])
            counts[name + "_" + arm] += int(clean[i])
            if i >= 2:
                counts[name + "_lost_hits"] += int(second and not good)
                counts[name + "_over_joint"] += int(clean[i] and not clean[1])
                counts[name + "_lost_joint"] += int(clean[1] and not clean[i])
        counts["gains"] += int(clean[-1] and not clean[0])
        counts["losses"] += int(clean[0] and not clean[-1])
    require(
        digest(labels) == lock["labels"]
        and digest(early) == sealed["predictions"]
        and digest(late) == final["forecast"],
        "decisions do not match seals",
    )
    require(
        len(early) == 4200 and all(x["hosts"] == 150 for x in by.values()),
        "missing outcomes",
    )
    tests = {}
    for omit in (None, *START):
        totals = Counter()
        for c, v in by.items():
            if c != omit:
                totals.update(v)
        test = check(
            totals["hosts"],
            totals["gains"],
            totals["losses"],
            totals["combined_controls"],
        )
        test.pop("guarded_singles")
        tests["none" if omit is None else str(omit)] = {**totals, **test}
    return {
        "by_first_sector": {str(c): v for c, v in by.items()},
        "omit": tests,
        "passed": all(x["passed"] for x in tests.values()),
        "production_eligible": False,
    }


def reveal(work):
    folder = work / "anonymous"
    for name in ("sealed.json", "forecast-seal.json", "lock.json"):
        require(load(folder / name) == load(HERE / name), "different commitments")
    predictions = load(folder / "predictions.json")
    forecasts = load(folder / "forecast.json")
    require(
        seal(load(folder / "lock.json"), predictions) == load(HERE / "sealed.json")
        and digest(forecasts) == load(HERE / "forecast-seal.json")["forecast"],
        "changed predictions",
    )
    labels = load(work / "labels.json")
    require(digest(labels) == load(HERE / "lock.json")["labels"], "changed assignments")
    with (folder / "pairs.jsonl").open("x") as out:
        for label in labels:
            packet = []
            for i, k in enumerate(label[-1]):
                a, b, g = predictions[k]
                packet.append(
                    [digest(a) if i else a, digest(b) if i else b, g, forecasts[k]]
                )
            out.write(
                json.dumps([label, packet], separators=(",", ":"), allow_nan=False)
                + "\n"
            )
    result = evaluate(folder)
    save(folder / "result.json", result)
    print(result["omit"]["none"])
    print("Passed full and seven omissions", result["passed"])


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "reveal":
        reveal(Path(sys.argv[2]))
    else:
        require(
            len(sys.argv) == 1 and evaluate(HERE) == load(HERE / "result.json"),
            "different result",
        )
        print("Verified 4200 decisions, both stages, five arms and seven omissions.")
