"""Bind a new study to the locked six-check benchmark without modifying it."""

import argparse
import sys
from contextlib import contextmanager
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE),
    str(HERE.parent / "uncertainty"),
    str(HERE.parent / "rivals"),
]
import pairs
import study
from study import bind, settings

LOCK = HERE / "lock.json"
SOURCES = (
    "../uncertainty/lock.json",
    "sample.py",
    "enrollment.json",
    "references.json",
    "Enrollment.md",
    "Protocol.md",
    "Interventions.md",
    "pairs.py",
    "trial.py",
    "predict.py",
    "decision.py",
    "results.py",
    "slip.py",
    "Slip.md",
    "coupled.py",
    "Coupled.md",
    "ratio.py",
    "Ratio.md",
)


@contextmanager
def scope(station=None):
    study.check(station)
    with (
        study.study(station),
        settings(
            bind,
            HERE=HERE,
            LOCK=LOCK,
            SOURCES=SOURCES,
            CHALLENGES=pairs.ALL,
            build_all=pairs.build,
        ),
        settings(study.draw, HERE=HERE),
        settings(study.binaries, HERE=HERE),
    ):
        yield
    study.check(station)


def check(station=None):
    with scope(station):
        return bind.check(station)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=("freeze", "prepare"))
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    with scope():
        if args.action == "freeze":
            bind.write(LOCK, bind.intake(args.work.resolve()))
        else:
            bind.prepare(args.work.resolve())
