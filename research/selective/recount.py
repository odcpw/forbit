"""Offline replay of the retired simulation, plus an after-the-fact ceiling on reranking."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run
import trial


def read(name):
    return json.loads((HERE / f"{name}.json").read_bytes())


def audit(seed, raw):
    truth = read("simulation")
    seals = {
        key: h
        for h, key in (
            line.split() for line in (HERE / "seals.sha256").read_text().splitlines()
        )
    }
    trial.require(
        trial.digest(seed) == truth["seed_sha256"] == seals["trial-seed"],
        "seed changed",
    )
    trial.require(
        trial.digest(raw) == truth["predictions_sha256"] == seals["trial-predictions"],
        "forecast changed",
    )
    predictions = json.loads(raw)
    result = trial.evaluate(seed, predictions)
    trial.require(result == {k: truth[k] for k in result}, "different verdict")
    # Outcomes below are used only to describe where opportunities were lost.
    counts = Counter()
    for q in range(trial.QUEUES):
        ranked = [[], []]
        for i in range(q * trial.SIZE, (q + 1) * trial.SIZE):
            name, _, label, _ = trial.design(seed, i)
            first, second = predictions[name]
            if first[0] is not None:
                trial.require(second[0] == first[0], "period or nomination removed")
                counts["priority_up"] += second[1] > first[1]
                counts["priority_down"] += second[1] < first[1]
                counts["priority_unchanged"] += second[1] == first[1]
            elif second[0] is not None:
                counts["added"] += 1
            for slot, (period, rank) in zip(ranked, (first, second), strict=True):
                if period is not None:
                    slot.append((-rank, name, trial.score(label, period)))

        def winner(slot):
            return min(slot) if slot else (None, None, False)

        before, after = map(winner, ranked)
        counts["different_selection"] += before[1] != after[1]
        accessible = any(r[2] for r in ranked[0])
        counts["primary_queue_has_correct_option"] += accessible
        counts["both_miss_despite_correct_primary_option"] += (
            accessible and not before[2] and not after[2]
        )
        counts["primary_correct_promoted_by_reranking"] += (
            accessible and not before[2] and after[2]
        )
        counts["correct_via_new_nomination"] += not accessible and after[2]
    return dict(counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = parser.parse_args()
    seed = bytes.fromhex((HERE / "retired-seed.hex").read_text())
    if args.predictions:
        raw = args.predictions.read_bytes()
    else:
        results, _ = run.forecasts(trial, seed, args.workers)
        raw = json.dumps(
            results, sort_keys=True, separators=(",", ":"), allow_nan=False
        ).encode()
    print(json.dumps(audit(seed, raw), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
