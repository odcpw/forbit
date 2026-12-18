"""Reserve disjoint fields, reusing the same stellar and catalogue filters."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "detuning"
sys.path.insert(0, str(PRIOR))
import trial
from trial import bind, settings


def run(group, action, work):
    trial.check()
    if group == "panel":
        module = trial.study.binaries.physical
    else:
        module = bind.enroll
        if action == "freeze":
            old = module.read(PRIOR / "enrollment.json")["inputs"]
            prev = module.read(work / "previous.json")
            excluded = set(module.read(work / "exclude.json"))
            if (
                module.sha(work / "previous.json") != old["selection.json"]
                or not set(prev) <= excluded
                or len(excluded) != 2794
                or module.sha(work / "fields.json") != old["fields.json"]
            ):
                raise ValueError("incomplete exclusions")
    with settings(module, HERE=HERE):
        getattr(module, action)(work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("group", choices=["roster", "panel"])
    parser.add_argument("action", choices=["freeze", "acquire", "verify"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    run(args.group, args.action, args.work.resolve())
