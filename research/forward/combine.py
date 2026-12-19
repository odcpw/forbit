"""One frozen synthetic forecast for the combined and competing rankings."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
from pathlib import Path
import secrets
import sys

from scipy.stats import binom

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "physical")]
import run as prior
import evaluate
import compete

pop, detect = prior.pop, prior.detect
require = pop.require
N = 4096
RIVALS = ("full", "no_binary")
ARMS = ("selective", "physics", "refined", "expanded", "both", *RIVALS)
LIMIT = 16 * 2**20


def seals():
    pairs = [line.split() for line in (HERE / "seals.sha256").read_text().splitlines()]
    return pop.base.distinct([(tag, h) for h, tag in pairs])


def write(path, raw, tag):
    require(len(raw) <= LIMIT, "report cap")
    if path.exists():
        require(path.read_bytes() == raw, "preserve original file")
    else:
        with path.open("xb") as dst:
            dst.write(raw)
    print(prior.digest(raw), tag)


def one(task):
    seed, i = task
    key, bank, (first, later) = pop.observation(seed, i)
    row = detect.forecast(first, later, bank)
    pair = (None, None)
    if row["scores"]["physics"]:
        options = detect.clocks.compare([first], bank)[0]
        pair = compete.pair(first, later, options)
    row["compete"] = dict(zip(RIVALS, pair, strict=True))
    check(row)
    return key, row


def predict(seed, workers):
    with ProcessPoolExecutor(workers) as pool:
        rows = list(pool.map(one, ((seed, i) for i in range(N)), chunksize=4))
    require(len(pop.base.distinct(rows)) == N, "roster")
    return rows


def check(row):
    scores = row["scores"]
    require(
        set(scores) == set(detect.ARMS) and set(row["compete"]) == set(RIVALS),
        "missing arm",
    )
    scores = {**scores, **row["compete"]}
    physics, expanded = scores["physics"], scores["expanded"]
    require(
        0 <= row["extra"] <= 3
        and (not physics or (expanded == physics and row["extra"] == 0)),
        "bank changed",
    )
    require(not expanded or physics or row["extra"] > 0, "unexplained new clock")
    for a in ARMS:
        item = scores[a]
        base = expanded if a in ("expanded", "both") else physics
        require((item is None) == (base is None), "nomination changed")
        if item is None:
            continue
        p, r = item
        require(math.isfinite(p) and p > 0 and math.isfinite(r), "invalid decision")
        if a in ("refined", "both"):
            require(r == base[1], "refinement changed rank")
        else:
            require(p == base[0], "changed period")
    require(not physics or scores["both"] == scores["refined"], "changed incumbent")
    return scores


def records(seed, rows):
    return list(prior.answers(seed, "simulation", None, rows))


def report(data):
    require(len(data) == N and len({key for key, _, _ in data}) == N, "wrong cohort")
    harms = (*evaluate.HARM, "empty")
    fields = ("nominees", "correct", *harms, *evaluate.PROTECT)
    counts = {a: Counter(dict.fromkeys(fields, 0)) for a in ARMS}
    results = {a: [] for a in ARMS}
    kinds = Counter()
    for start in range(0, N, 4):
        queues = {a: [] for a in ARMS}
        for key, label, row in data[start : start + 4]:
            kinds[label["kind"]] += 1
            scores = check(row)
            for a in ARMS:
                if scores[a]:
                    period, rank = scores[a]
                    queues[a].append((-rank, key, period, label))
        for arm, queue in queues.items():
            c = counts[arm]
            c["nominees"] += len(queue)
            if not queue:
                c["empty"] += 1
                results[arm].append((None, False))
                continue
            _, key, p, label = min(queue)
            category = evaluate.error_type(label, p)
            c[category] += 1
            ok = category == "correct"
            results[arm].append((key, ok))
            if ok:
                c["weak_correct"] += int(label["weak"])
                c["faint_correct"] += int(label["faint"])
            else:
                c["false_reviews"] += 1
                c["wrong_period" if label["kind"] == "target" else "controls"] += 1
    require(
        all(
            c["correct"] + c["false_reviews"] + c["empty"] == N // 4
            for c in counts.values()
        ),
        "budget",
    )

    def contrast(arm, control, minimum):
        paired = evaluate.paired(results[arm], results[control])
        wins, losses = paired["wins"], paired["losses"]
        p = float(binom.sf(wins - 1, wins + losses, 0.5)) if wins + losses else 1.0
        gates = dict(net=paired["net"] >= minimum, paired=p <= 0.01)
        for k in harms:
            gates[k] = counts[arm][k] <= counts[control][k]
        for k in evaluate.PROTECT:
            gates[k] = counts[arm][k] >= counts[control][k]
        return dict(pair=paired, one_sided=p, gates=gates, passed=all(gates.values()))

    comparisons = {
        a: contrast("both", a, 1 if a == "refined" else 32)
        for a in ("selective", "physics", "refined")
    }
    timing = evaluate.paired(results["both"], results["expanded"])
    require(not timing["different_host"], "timing changed winner")
    return dict(
        synthetic=True,
        queues=N // 4,
        classes=kinds,
        arms=counts,
        both_vs=comparisons,
        combined_pass=all(c["passed"] for c in comparisons.values()),
        full_vs_physics=contrast("full", "physics", 32),
        descriptive=dict(
            both_vs_expanded=timing,
            full_vs_no_binary=evaluate.paired(results["full"], results["no_binary"]),
        ),
        promoted=False,
    )


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare", "predict", "score", "recount"])
    parser.add_argument("folder", nargs="?", type=Path)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = parser.parse_args()
    folder = args.folder
    if folder is None and args.action != "recount":
        parser.error("supply a private run directory")
    if args.action == "prepare":
        folder.mkdir(mode=0o700, exist_ok=False)
        write(folder / "seed", secrets.token_bytes(32), "combined-seed")
        return
    locks = seals()
    replay = args.action == "recount"
    seed = (
        bytes.fromhex((HERE / "retired-seed.hex").read_text())
        if replay
        else (folder / "seed").read_bytes()
    )
    require(
        len(seed) == 32 and prior.digest(seed) == locks["combined-seed"],
        "seed mismatch",
    )
    require(locks["combined-seed"] != locks["reliability-seed"], "reused seed")
    if args.action == "predict":
        write(
            folder / "forecasts.json",
            prior.encode(predict(seed, args.workers)),
            "combined-forecasts",
        )
        return
    for study in ("combined", "reliability"):
        tag = locks[study + "-forecasts"]
        require(
            len(tag) == 64 and len(bytes.fromhex(tag)) == 32, "forecast commitments"
        )
    raw = (
        prior.encode(predict(seed, args.workers))
        if replay
        else (folder / "forecasts.json").read_bytes()
    )
    require(prior.digest(raw) == locks["combined-forecasts"], "forecast mismatch")
    rows = json.loads(raw, object_pairs_hook=pop.base.distinct)
    print(
        json.dumps(
            report(records(seed, rows)), indent=2, sort_keys=True, allow_nan=False
        )
    )


if __name__ == "__main__":
    main()
