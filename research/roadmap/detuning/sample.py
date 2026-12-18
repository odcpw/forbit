"""New disjoint reserve under the original sampling and catalogue rules."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "uncertainty"
sys.path.insert(0, str(PRIOR))
import study
from study import bind


def sample(group, action, work):
    study.check()
    if group == "panel":
        physical = study.binaries.physical
        with study.settings(physical, HERE=HERE):
            return getattr(physical, action)(work)
    enroll = bind.enroll
    if action == "freeze":
        inputs = bind.read(PRIOR / "enrollment.json")["inputs"]
        if bind.sha(work / "previous.json") != inputs["selection.json"]:
            raise ValueError("wrong previous cohort")
        prior = set(bind.read(work / "previous.json"))
        exclusions = set(bind.read(work / "exclude.json"))
        if not prior <= exclusions or len(exclusions) != 2386:
            raise ValueError("incomplete exclusions")
    with study.settings(enroll, HERE=HERE):
        return getattr(enroll, action)(work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("sample", choices=["roster", "panel"])
    parser.add_argument("action", choices=["freeze", "acquire", "verify"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    sample(args.sample, args.action, args.work.resolve())
