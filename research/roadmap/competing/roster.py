"""Run the closed study's roster procedure with a new output directory."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "joint17"))
import enroll
import integrity


def roster(action, path):
    integrity.check()
    previous = enroll.read(enroll.HERE / "enrollment.json")
    if action == "freeze":
        if enroll.sha(path / "previous.json") != previous["inputs"]["selection.json"]:
            raise ValueError("previous roster not authenticated")
        if not set(enroll.read(path / "previous.json")).issubset(
            enroll.read(path / "exclude.json")
        ):
            raise ValueError("previous hosts must be excluded")
    # enroll uses HERE only as the directory of its output commitment.
    enroll.HERE = HERE
    return getattr(enroll, action)(path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["freeze", "acquire", "verify"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    roster(args.action, args.work.resolve())
