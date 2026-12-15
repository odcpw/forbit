"""Public replay of the anonymized vote ledger and the registered decision."""

import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0, str(HERE))
from design import PER_RUN, RUNS, check, plan, require

COLUMNS = ["run", "single_id", "pair_id", "single_votes", "pair_votes"]


def digest(doc):
    return hashlib.sha256(
        json.dumps(doc, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


def files():
    source = [
        HERE / p
        for p in (
            "Protocol.md",
            "design.py",
            "expand.py",
            "enroll.py",
            "trial.py",
            "score.py",
            "validate.py",
        )
    ]
    source.extend(
        [
            BASE / "round-five/transit/collect.py",
            BASE / "round-five/summary.json",
            BASE / "round-four/adaptive/standalone.py",
        ]
    )
    source.extend(
        BASE / "round-three/blind" / name
        for name in ("estimator.py", "population.py", "recurrence.py")
    )
    hashes = {
        str(p.relative_to(BASE)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in source
    }
    for name, expected in {
        "round-six/transit/Protocol.md": "4dab743f9ccf53bd124761d07691473ca196f94ab099fa1b75980a211e4c1273",
        "round-six/transit/design.py": "dceed94a6f28bb0e8cf6f04e549012e625cba751d208fcf37b8ff872a5480f24",
        "round-three/blind/recurrence.py": "df187d53c85f3b5a275993c6a2a40e0527f45e6b7e704b8089348b6c174c429e",
        "round-three/blind/estimator.py": "166d4e21d2d1ab58a74d1798b0a42393d899c966a479e5118d030749ff31b694",
        "round-three/blind/population.py": "49de556bba1b932e022bfda204d3b3631fdb139262703f3d091816d5db020303",
        "round-four/adaptive/standalone.py": "4bcac3c66e4ce348ae50a278f3af9b1853dbaa3d11ab0564d202f13f54a57b71",
        "round-five/transit/collect.py": "ef5c4ba82fd322ed2d7d444a2ac9f0784b459fae2a5c0f2e93bef760f691aa16",
        "round-five/summary.json": "55958e7d58074e74b7db4ef0382f966ba6d87a1878e021840495a6efabeee720",
    }.items():
        require(hashes[name] == expected, "registered method or archive changed")
    return hashes


def evaluate(folder):
    lock = json.loads((folder / "lock.json").read_bytes())
    seal = json.loads((folder / "sealed.json").read_bytes())
    require(
        lock["files"] == files() and seal["lock"] == digest(lock),
        "code or input lock changed",
    )
    require(
        lock["admission"]["entered"] == dict.fromkeys(RUNS, PER_RUN)
        and plan()["joint_floor"] >= 0.9,
        "admission mismatch",
    )
    labels, votes, counts = [], {}, Counter()
    by_run = {
        name: Counter(
            {
                k: 0
                for k in [
                    "hosts",
                    "guarded",
                    "separated",
                    "guarded_singles",
                    "separated_singles",
                    "gain",
                    "loss",
                ]
            }
        )
        for name in RUNS
    }
    with (folder / "votes.tsv").open() as fp:
        rows = csv.reader(fp, delimiter="\t")
        require(next(rows) == COLUMNS, "vote schema changed")
        for run, a, b, s, p in rows:
            require(run in by_run, "unknown observing run")
            counts[run] += 1
            labels.append([run, a, b])
            for tag, v in ((a, s), (b, p)):
                require(
                    tag not in votes
                    and re.fullmatch("[a-f0-9]{32}", tag)
                    and re.fullmatch("[01]{2}", v),
                    "invalid or duplicate vote",
                )
                votes[tag] = v
            separated = s[0] == "0" and p[0] == "1"
            guarded = s[1] == "0" and p[1] == "1"
            by_run[run].update(
                hosts=1,
                guarded=int(guarded),
                separated=int(separated),
                gain=int(guarded and not separated),
                loss=int(separated and not guarded),
                guarded_singles=int(s[1]),
                separated_singles=int(s[0]),
            )
    require(
        counts == dict.fromkeys(RUNS, PER_RUN)
        and digest(sorted(labels)) == lock["labels"],
        "missing hosts or changed truth",
    )
    require(digest(votes) == seal["votes"], "anonymous decisions changed")
    tests = {}
    for skip in ("none", *RUNS):
        total = sum((v for run, v in by_run.items() if run != skip), Counter())
        tests[skip] = check(
            total["hosts"], total["gain"], total["loss"], total["guarded_singles"]
        )
        tests[skip].update(
            {k: total[k] for k in ("separated", "guarded", "separated_singles")}
        )
    return {
        "per_run": by_run,
        "omit": tests,
        "primary": plan(),
        "sensitivity_gain_005": plan(gain=0.05),
        "mechanism_passed": all(v["passed"] for v in tests.values()),
        "production_eligible": False,
    }


if __name__ == "__main__":
    actual = evaluate(HERE)
    require(actual == json.loads((HERE / "result.json").read_bytes()), "result changed")
    print(
        "Verified",
        actual["omit"]["none"]["hosts"],
        "pairs and all omissions. Mechanism passed:",
        actual["mechanism_passed"],
    )
