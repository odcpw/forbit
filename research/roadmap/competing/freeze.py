"""Bind the selection policy, evaluation, reference commitments and station inputs."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from roster import enroll, integrity

read, write, sha = enroll.read, enroll.write, enroll.sha
LOCK = HERE / "lock.json"
SOURCES = (
    "Enrollment.md",
    "roster.py",
    "enrollment.json",
    "Protocol.md",
    "Methods.md",
    "Geometry.md",
    "selector.py",
    "freeze.py",
    "package.py",
    "search.py",
    "evaluate.py",
    "evidence.py",
    "reference.py",
    "References.md",
    "references.json",
    "../joint17/lock.json",
)


def hashes():
    return {name: sha(HERE / name) for name in SOURCES}


def check(station=None):
    integrity.check(station)
    lock = read(LOCK)
    if hashes() != lock["sources"]:
        raise ValueError("changed protocol, inputs or measurement code")
    return lock


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("work", type=Path)
    work = parser.parse_args().work.resolve()
    import reference
    from roster import roster

    physical = work / "physical"
    reference.verify(physical)
    if read(physical / "commitment.json") != read(HERE / "references.json"):
        raise ValueError("wrong public commitment")
    selection = roster("verify", work)
    if selection != enroll.select(work, (work / "seed").read_bytes())[0] or len(
        read(work / "acquisition.json")
    ) != len(selection):
        raise ValueError("selection or intake changed")
    write(
        LOCK,
        {
            "sources": hashes(),
            "slots": 7 * enroll.N + len(read(work / "physical/packet/tasks.json")),
            "references": sha(work / "physical/receipt.json"),
            "acquisition": sha(work / "acquisition.json"),
        },
    )
