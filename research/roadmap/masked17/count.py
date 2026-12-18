"""Verify and compare the two frozen early choices on the same later visits."""

import json
import math
import sys
from collections import Counter
from itertools import pairwise
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from make import ARMS, checked, digest, read, require, sources, write


def chain(names):
    require(read(HERE / "design.json")["sources"] == sources(), "software")
    for a, b in pairwise(names):
        require(
            read(HERE / (b + ".json"))[a]
            == digest((HERE / (a + ".json")).read_bytes()),
            "chain",
        )


def seal(phase, folder):
    names = (
        ["design", "inputs"] if phase == "choose" else ["design", "inputs", "choices"]
    )
    chain(names)
    file = folder / (phase + ".json")
    doc = read(file)
    require(len(doc) == 400, "membership")
    parent = names[-1]
    value = {
        parent: digest((HERE / (parent + ".json")).read_bytes()),
        phase: digest(file.read_bytes()),
    }
    if phase == "choose":
        require(not (folder / "assess.json").exists(), "late results already present")
        write(HERE / "choices.json", value)
    else:
        write(HERE / "seal.json", value)


def hit(trial, target, start, end):
    p, h, d = target
    period = trial["period"]
    if abs(period / p - 1) > 0.0002:
        return False
    a, b = math.ceil((start - h) / p), math.floor((end - h) / p)
    return a <= b and all(
        abs(math.remainder(h + i * p - trial["epoch"], period)) <= d / 2 for i in (a, b)
    )


def reveal(folder):
    chain(["design", "inputs", "choices", "seal"])
    choices = checked(folder / "choose.json", read(HERE / "choices.json")["choose"])
    results = checked(folder / "assess.json", read(HERE / "seal.json")["assess"])
    answers = checked(folder / "answers.json", read(HERE / "inputs.json")["answers"])
    rows = []
    for tags, target in answers:
        entry = {}
        for arm, tag in zip(ARMS, tags, strict=True):
            c, r = choices.pop(tag), results.pop(tag)
            if c is None:
                require(r is None, "missing choice")
                entry[arm] = None
                continue
            out = {"repeat": c["repeat"], "used": c["used"], "decisions": []}
            if r:
                for f, d in zip(c["clocks"], r["decisions"], strict=True):
                    right = arm in ("long", "both") and hit(
                        f, target, c["span"][0], r["end"]
                    )
                    out["decisions"].append(dict(d, match=right))
            entry[arm] = out
        rows.append(entry)
    require(not choices and not results, "unused decisions")
    tally(rows)
    write(HERE / "votes.json", rows)
    write(
        HERE / "join.json",
        {k: digest((HERE / (k + ".json")).read_bytes()) for k in ("votes", "seal")},
    )


def tally(rows):
    require(len(rows) == 100 and all(set(r) == set(ARMS) for r in rows), "roster")
    report = {}
    for arm in ARMS:
        totals = Counter()
        for row in rows:
            item = row[arm]
            if item is None:
                totals["no_choice"] += 1
                continue
            totals["different_repeat"] += int(not item["repeat"])
            totals["searched_again"] += int(item["used"])
            if not item["decisions"]:
                totals["no_late_series"] += 1
                continue
            require(len(item["decisions"]) == 2, "decisions")
            totals["measured"] += 1
            states = []
            for label, d in zip(("original", "masked"), item["decisions"], strict=True):
                require(not d["clear"] or d["events"] > 0, "no events")
                values = {
                    "proposal": d["match"],
                    "correct": d["match"] and d["clear"],
                    "alert": d["clear"],
                    "other": d["clear"] and not d["match"],
                    "zero_late_events": not d["events"],
                    "quiet_unmeasured": d["quiet"] is None,
                    "quiet_high": d["quiet"] is True,
                }
                states.append(values)
                for key, flag in values.items():
                    totals[label + "/" + key] += int(flag)
            for key in ("proposal", "correct", "other", "alert"):
                before, after = (s[key] for s in states)
                totals[key + "/added"] += int(after and not before)
                totals[key + "/lost"] += int(before and not after)
        report[arm] = dict(totals)
    complete = sum(all(r[a] and r[a]["decisions"] for a in ARMS) for r in rows)

    def delta(arm, k):
        return report[arm].get(k + "/added", 0) - report[arm].get(k + "/lost", 0)

    checks = {
        "coverage": complete >= 90,
        "repeat": sum(v.get("different_repeat", 0) for v in report.values()) == 0,
        "both": delta("both", "correct") >= 5,
        "long": delta("long", "correct") >= -1,
        "negative": all(delta(a, "alert") <= 0 for a in ("neither", "short")),
        "off_target": all(delta(a, "other") <= 0 for a in ("both", "long")),
    }
    return {
        "arms": report,
        "complete": complete,
        "checks": checks,
        "design_larger_test": all(checks.values()),
        "promoted": False,
    }


if __name__ == "__main__":
    if len(sys.argv) == 1:
        chain(["design", "inputs", "choices", "seal", "join"])
        rows = checked(HERE / "votes.json", read(HERE / "join.json")["votes"])
        print(json.dumps(tally(rows), sort_keys=True, indent=2))
    elif sys.argv[1] == "reveal":
        reveal(Path(sys.argv[2]))
    elif sys.argv[1] in ("choose", "assess"):
        seal(sys.argv[1], Path(sys.argv[2]))
    else:
        raise ValueError("unknown command")
