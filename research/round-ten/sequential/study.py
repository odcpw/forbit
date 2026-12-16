"""Development replay on the spent three-sector sample. Read-only inputs."""

import argparse
import itertools
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from monitor import NINE, replay

# isort: split
TRIAL = NINE / "trial"
sys.path.insert(0, str(TRIAL))

from common9 import load, require, seal, sha, validate_inputs
from results import EMPTY, evaluate, hit

RULES = {str(r): (r, False) for r in (5, 20, 100, 1000)} | {"bounded": (20, True)}
CODE = {
    "conflict": "X",
    "supported": "S",
    "contradicted": "C",
    "window": "W",
    "depth": "D",
    "events": "E",
    "uncertain": "U",
}
KEYS = {v: k for k, v in CODE.items()}


def measure(task):
    folder, token, hashes, pair = task

    def read(index):
        path = folder / ("early", "future")[index] / (token + ".npz")
        require(sha(path.read_bytes()) == hashes[index], "changed observations")
        with np.load(path, allow_pickle=False) as doc:
            return doc["t"], doc["y"]

    visits = list(replay(*read(0), pair, *read(1)))
    require(visits, "missing archived visit")
    codes = ["".join(CODE[x.reason(*rule)] for x in visits) for rule in RULES.values()]
    scores = visits[-1].scores
    rival = max((k for k in scores if k != "pair"), key=scores.get).split("_")[0]
    return "\t".join([token, rival, *codes])


def archive(folder, workers):
    lock, cases = validate_inputs(folder)
    pred = load(folder / "predictions.json")
    require(seal(lock, pred) == load(TRIAL / "sealed.json"), "changed proposals")
    tasks = [
        (folder, token, cases[token], b)
        for token, (_, b, _) in sorted(pred.items())
        if b
    ]
    with ProcessPoolExecutor(workers) as pool:
        return "".join(row + "\n" for row in pool.map(measure, tasks, chunksize=4))


def first(seq):
    """Earliest crossing of either boundary, with unresolved cases left pending."""
    for i, decision in enumerate(seq, 1):
        if decision in "SC":
            return decision, i
    return "P", len(seq)


def terminal(seq):
    return seq[-1] if seq[-1] in "SC" else "P"


def describe(groups, ledger, odds, activity):
    by_kind = {
        k: Counter() for k in ("correct", "wrong", "single", "untouched", "binary")
    }
    hosts, burden, waiting, transitions = Counter(), Counter(), Counter(), Counter()
    for tags, correct in groups:
        initial, final = [], []
        for i, (token, passes) in enumerate(tags):
            if not (token and (passes or not activity)):
                initial.append("-")
                final.append("-")
                continue
            seq = ledger[token][odds]
            voted, look = first(seq)
            end = terminal(seq)
            initial.append(voted)
            final.append(end)
            kind = ("correct" if correct else "wrong", "single", "untouched", "binary")[
                i
            ]
            row = by_kind[kind]
            row["routed"] += 1
            row["first_" + voted] += 1
            row["last_" + KEYS[seq[-1]]] += 1
            row["path_" + voted + end] += 1
            if odds == "20" and seq[-1] in "CU":
                row["rival_" + seq[-1] + "_" + ledger[token]["rival"]] += 1
            row["crossed_both"] += int("S" in seq and "C" in seq)
            transitions[voted + end] += 1
            waiting["first_" + voted + "_look_" + str(look)] += 1
            waiting["look_budget"] += len(seq)
            waiting["looks_consumed"] += look
            for idx, state in enumerate(seq, 1):
                if state == "W":
                    waiting["insufficient_windows_at_" + str(idx)] += 1
        for name, votes in (("first", initial), ("last", final)):
            controls = votes[1:]
            burden[name + "_control_hosts_supported"] += int("S" in controls)
            burden[name + "_control_hosts_pending"] += int("P" in controls)
            burden[name + "_control_hosts_pending_or_supported"] += int(
                any(v in "PS" for v in controls)
            )
            if correct and votes[0] == "S":
                hosts[name + "_clean"] += int("S" not in controls)
                hosts[name + "_clean_resolved"] += int(
                    not any(v in "PS" for v in controls)
                )
    return {
        "hosts": len(groups),
        "recovery": hosts,
        "burden": burden,
        "paths": transitions,
        "timing": waiting,
        "cases": by_kind,
    }


def summarize(text):
    require(evaluate(TRIAL) == load(TRIAL / "result.json"), "old ledger mismatch")
    ledger = {}
    for line in text.splitlines():
        tag, rival, *paths = line.split("\t")
        require(
            tag not in ledger
            and len(paths) == len(RULES)
            and rival
            in (
                "noise",
                "single",
                "eclipse",
                "half",
                "alternating",
                "wave",
                "lost",
                "once",
            )
            and len({len(x) for x in paths}) == 1
            and paths[0]
            and set("".join(paths)) <= KEYS.keys(),
            "invalid paths",
        )
        for column in zip(*paths[:-1], strict=True):
            for low, high in itertools.pairwise(column):
                require(
                    high == low or (low in "SC" and high in "UDE"), "threshold reversal"
                )
        ledger[tag] = dict(zip(RULES, paths, strict=True)) | {"rival": rival}
    groups, seen = [], set()
    for line in (TRIAL / "pairs.jsonl").read_text().splitlines():
        (_, _, truth, tokens), packets = json.loads(line)
        tags = []
        for i, (key, (_, b, activity, forecast)) in enumerate(
            zip(tokens, packets, strict=True)
        ):
            proposed = bool(b) if not i else b != EMPTY
            if proposed:
                require(
                    (ledger[key]["20"][-1] == "S") == forecast,
                    "terminal prediction differs from sealed forecast",
                )
                seen.add(key)
            tags.append((key if proposed else None, activity))
        groups.append((tags, hit(packets[0][1], truth)))
    require(seen == ledger.keys(), "changed enrollment")
    return {
        "development_only": True,
        "paths_sha256": sha(text.encode()),
        "joint": describe(groups, ledger, "20", False),
        "after_activity": {str(r): describe(groups, ledger, r, True) for r in RULES},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if args.archive:
        require(
            args.output and not args.output.resolve().is_relative_to(NINE.parents[1]),
            "fresh private output directory required",
        )
        args.output.mkdir()
        records = archive(args.archive, args.workers)
        report = summarize(records)
        (args.output / "votes.tsv").write_text(records)
        (args.output / "summary.json").write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n"
        )
    else:
        require(args.output is None, "pass --archive to recompute measurements")
        report = summarize((HERE / "votes.tsv").read_text())
        require(report == load(HERE / "summary.json"), "different development summary")
    print("Verified every terminal support decision against the earlier forecast.")
    print("Joint transitions", dict(report["joint"]["paths"]))
