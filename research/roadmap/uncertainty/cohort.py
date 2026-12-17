"""Apply the locked roster and catalogue rules to a new spatially disjoint sample."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "rivals"
sys.path.insert(0, str(PRIOR))
import bind
from binaries import physical
from bind import enroll, read, sha


def roster(action, work):
    bind.check()
    if action == "freeze":
        inputs = read(PRIOR / "enrollment.json")["inputs"]
        if sha(work / "previous.json") != inputs["selection.json"]:
            raise ValueError("wrong previous cohort")
        old = set(read(work / "previous.json"))
        exclusions = set(read(work / "exclude.json"))
        if not old <= exclusions or len(exclusions) != 1975:
            raise ValueError("incomplete prior exclusions")
    enroll.HERE = HERE
    return getattr(enroll, action)(work)


def panel(action, work):
    physical.HERE = HERE
    return getattr(physical, action)(work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("sample", choices=["roster", "panel"])
    parser.add_argument("action", choices=["freeze", "acquire", "verify"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    (roster if args.sample == "roster" else panel)(args.action, args.work.resolve())
