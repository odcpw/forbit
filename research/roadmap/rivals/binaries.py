"""Apply the unchanged binary catalogue selection to the new, disjoint sky area."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lattice"))
import physical


def panel(action, work):
    # Only the enrollment commitment moves. The selection, caps and
    # ordering rules are identical, including any exhausted category.
    physical.HERE = HERE
    return getattr(physical, action)(work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["freeze", "acquire", "verify"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    panel(args.action, args.work.resolve())
