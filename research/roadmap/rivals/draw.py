"""A fresh draw using the same roster rules as the closed period studies."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "lattice"
sys.path.insert(0, str(PRIOR))
import custody
from roster import enroll

read, sha, write = enroll.read, enroll.sha, enroll.write


def roster(action, work):
    custody.check()
    if action == "freeze":
        last = read(PRIOR / "enrollment.json")
        if sha(work / "previous.json") != last["inputs"]["selection.json"]:
            raise ValueError("wrong prior cohort")
        if not set(read(work / "previous.json")).issubset(read(work / "exclude.json")):
            raise ValueError("previous cohort not excluded")
    enroll.HERE = HERE
    return getattr(enroll, action)(work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["freeze", "acquire", "verify"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    roster(args.action, args.work.resolve())
