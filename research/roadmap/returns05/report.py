"""Offline public recount. Absolute times, periods, flux and join key stay private."""

import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from contrast import LIMIT
from visits import load, require, sha, validate


def fingerprint(records):
    return hashlib.sha256(
        json.dumps(
            sorted(json.dumps(c, sort_keys=True, allow_nan=False) for c in records)
        ).encode()
    ).hexdigest()


def evaluate(case):
    designs, scores = case["record"]
    require(len(designs) == len(scores) and len(scores) in (1, 2), "visit count")

    def state(i, name):
        d = designs[i][name]
        s = scores[i][name]
        require((d is None) == (s is None), "mask mismatch")
        if d is None:
            return None
        require(
            0 <= d["gap"] <= d["upper"] + 1.0e-6 and math.isfinite(s),
            "invalid contrast",
        )
        if d["gap"] < LIMIT:
            return "ambiguous"
        return "supported" if s > 0 else "opposed"

    scheduled = 0
    if len(designs) == 2 and all(d["robust"] is not None for d in designs):
        scheduled = int(
            designs[1]["robust"]["gap"] > designs[0]["robust"]["upper"] + 1.0e-8
        )
    return {
        "nominal": state(0, "nominal"),
        "robust": state(0, "robust"),
        "selected": state(scheduled, "robust"),
        "changed": scheduled,
        "two": int(len(designs) == 2),
        "both": int(
            len(designs) == 2 and all(d["robust"] is not None for d in designs)
        ),
    }


def summarize(cases):
    count = Counter()
    for case in cases:
        r = evaluate(case)
        right = case["match"][0] if case["match"] else None
        count.update(
            n=1,
            second_available=r["two"],
            both_usable=r["both"],
            changed=r["changed"],
            correct_early=int(right is True),
            rival_correct=int(bool(case["match"] and case["match"][1])),
        )
        for method in ("nominal", "robust", "selected"):
            count[method + "/" + (r[method] or "unmeasured")] += 1
            if r[method] == "supported":
                count[
                    method
                    + "/"
                    + {True: "right", False: "wrong", None: "unlabelled"}[right]
                ] += 1
        for start in ("nominal", "robust"):
            old = r[start] == "supported"
            new = r["selected"] == "supported"
            count[start + "/added"] += int(new and not old)
            count[start + "/removed"] += int(old and not new)
            count[start + "/correct_added"] += int(new and not old and right is True)
            count[start + "/correct_removed"] += int(old and not new and right is True)
            count[start + "/incorrect_added"] += int(new and not old and right is False)
            count[start + "/incorrect_removed"] += int(
                old and not new and right is False
            )
    return dict(count)


def tally(rows):
    require(
        len(rows) == 227
        and all(r["group"] in {"main", "cu7", "short", "controls"} for r in rows),
        "membership",
    )
    real = [r for r in rows if r["group"] != "controls"]
    simulated = [r for r in rows if r["group"] == "controls"]
    require(
        len(real) == 117
        and len(simulated) == 110
        and all(len(r["cases"]) == 1 for r in real)
        and all(len(r["cases"]) == 3 for r in simulated),
        "arm counts",
    )
    arms = {"real": [r["cases"][0] for r in real]}
    for g in ("main", "cu7", "short"):
        arms[g] = [r["cases"][0] for r in real if r["group"] == g]
    for j, arm in enumerate(("unchanged", "one_dip", "two_dips")):
        arms[arm] = [r["cases"][j] for r in simulated]
    report = {k: summarize(v) for k, v in arms.items()}
    require(
        report["real"]["second_available"] == 62
        and report["unchanged"]["second_available"] == 83,
        "visit assignments",
    )
    r = report["real"]
    flags = report["unchanged"]
    tests = {
        "coverage": r["n"] - r.get("nominal/unmeasured", 0) >= 105
        and flags["n"] - flags.get("nominal/unmeasured", 0) >= 99,
        "more_supported_correct": r["nominal/correct_added"]
        - r["nominal/correct_removed"]
        >= 5,
        "no_extra_supported_wrong": r["nominal/incorrect_added"]
        <= r["nominal/incorrect_removed"],
        "no_extra_control": flags["nominal/added"] <= flags["nominal/removed"],
        "selection_added_value": r["robust/correct_added"] > r["robust/correct_removed"]
        and r["robust/incorrect_added"] <= r["robust/incorrect_removed"],
        "injection_retention": all(
            report[k]["nominal/correct_added"] >= report[k]["nominal/correct_removed"]
            for k in ("one_dip", "two_dips")
        ),
    }
    return {
        "groups": report,
        "pilot_checks": tests,
        "warrants_replication": all(tests.values()),
        "promoted": False,
    }


def replay():
    validate()
    for earlier, later in (
        ("lock", "schedule"),
        ("schedule", "choice"),
        ("choice", "seal"),
        ("seal", "join"),
        ("votes", "join"),
    ):
        require(
            sha(HERE / (earlier + ".json")) == load(HERE / (later + ".json"))[earlier],
            "broken record",
        )
    votes = load(HERE / "votes.json")
    cells = [c["record"] for r in votes for c in r["cases"]]
    require(
        fingerprint(cells) == load(HERE / "seal.json")["cards"],
        "changed anonymous predictions",
    )
    return tally(votes)


if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, indent=2, allow_nan=False))
