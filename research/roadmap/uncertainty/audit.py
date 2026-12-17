"""Reuse the frozen join and 26 gates, then isolate the three new tests."""

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT), str(ROOT.parent / "rivals"), str(ROOT.parent / "lattice")]
import assess
import compare
import increment
import recount
import timing_calibration
from study import HERE, LOCK, bind, settings, study

PUBLIC = HERE / "votes.jsonl"
original_decision = recount.decide
original_summary = compare.summarize


def decide(test, arms, q, refs):
    # The old Gaia diagnostic indexes both modalities. Add zero contributions
    # only to that calculation. Never insert stars or pad the reported panel.
    if "rv" in refs or set(refs) != {"eclipse", "kepler"}:
        raise ValueError("unexpected reference groups")
    empty = {"switched": 0, "lost": 0, "gained": 0, "accepted_lost": 0}
    result = original_decision(test, arms, q, dict(refs, rv=empty))
    result["absent_reference_groups"] = ["rv"]
    return result


def summarize(rows, real, stress):
    # The local settings include holds because the old default argument
    # captured the original three-test tuple at function definition.
    with (
        settings(
            compare,
            HERE=HERE,
            TESTS=increment.TESTS,
            holds=increment.holds,
            coalition=increment.coalition,
        ),
        settings(recount, decide=decide),
    ):
        report = original_summary(rows, real, stress)
    if len(report["decision"]["gates"]) != 26:
        raise ValueError("changed gates")
    report["increment"] = increment.measure(rows, real, stress, report)
    report["timing"] = timing_calibration.summarize(rows)
    return report


def run(work=None):
    with (
        study(),
        settings(assess, HERE=HERE, LOCK=LOCK, PUBLIC=PUBLIC),
        settings(compare, summarize=summarize),
    ):
        if work is not None:
            if PUBLIC.exists() or (HERE / "join.json").exists():
                raise ValueError("already opened")
            with settings(
                assess,
                annotate=timing_calibration.annotator(work.resolve(), assess.annotate),
            ):
                assess.reveal(work.resolve())
            bind.write(HERE / "join.json", assess.join())
        if bind.read(HERE / "join.json") != assess.join():
            raise ValueError("changed join")
        with PUBLIC.open() as f:
            return assess.tally([json.loads(line) for line in f])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reveal", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.reveal), sort_keys=True, indent=2, allow_nan=False))
