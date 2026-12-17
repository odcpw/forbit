"""Run the frozen custody code with a new root and a chained source lock."""

import argparse
import sys
from contextlib import contextmanager
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "rivals")]
import binaries
import draw
from cohort import bind

LOCK = HERE / "lock.json"
SOURCES = (
    "../rivals/lock.json",
    "cohort.py",
    "enrollment.json",
    "references.json",
    "Enrollment.md",
    "study.py",
    "Protocol.md",
    "Increment.md",
    "ephemeris.py",
    "Ephemeris.md",
    "coverage_guard.py",
    "Coverage.md",
    "physical_fit.py",
    "Physical.md",
    "score_uncertainty.py",
    "increment.py",
    "timing_calibration.py",
    "audit.py",
)


@contextmanager
def settings(module, **values):
    """Scope the file constants of a frozen command to a single-process invocation."""
    old = {key: getattr(module, key) for key in values}
    try:
        vars(module).update(values)
        yield
    finally:
        vars(module).update(old)


@contextmanager
def study(station=None):
    # Check the entire dependency chain with its original paths first.
    # Then reuse the prior sampling, injection and assignment functions unchanged.
    bind.check(station)
    with (
        settings(bind, HERE=HERE, LOCK=LOCK, SOURCES=SOURCES),
        settings(draw, HERE=HERE),
        settings(binaries, HERE=HERE),
        settings(bind.enroll, HERE=HERE),
        settings(binaries.physical, HERE=HERE),
    ):
        yield
    bind.check(station)


def check(station=None):
    with study(station):
        return bind.check(station)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["freeze", "prepare"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    with study():
        if args.action == "freeze":
            bind.write(LOCK, bind.intake(work))
        else:
            bind.prepare(work)
