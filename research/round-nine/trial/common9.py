"""Shared commitments. No assignment or scorer imports."""

import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
EIGHT = BASE / "round-eight"
sys.path.insert(0, str(BASE / "round-six/transit"))
from design import require
from validate import digest


def sha(data):
    return hashlib.sha256(data).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def save(path, doc):
    with path.open("x") as f:
        json.dump(doc, f, sort_keys=True, allow_nan=False, indent=1)
        f.write("\n")


def methods():
    root = BASE.parent
    prior = EIGHT / "joint/lock.json"
    inherited = load(prior)["sources"]
    require(
        all(sha((root / p).read_bytes()) == v for p, v in inherited.items()),
        "inherited method drift",
    )
    paths = [
        HERE / name
        for name in (
            "Protocol.md",
            "triples.py",
            "cohort.py",
            "stars.py",
            "prepare.py",
            "common9.py",
            "make.py",
            "run.py",
            "results.py",
        )
    ]
    paths.extend(
        (
            prior,
            EIGHT / "transfer/spoc.py",
            EIGHT / "transfer/archive.py",
            BASE / "round-six/transit/enroll.py",
            HERE.parent / "rotation/activity.py",
            HERE.parent / "forecast/predict.py",
        )
    )
    return {
        **inherited,
        **{str(p.relative_to(root)): sha(p.read_bytes()) for p in paths},
    }


def validate_inputs(root):
    lock = load(root / "lock.json")
    require(
        lock == load(HERE / "lock.json") and lock["methods"] == methods(),
        "unregistered method or inputs",
    )
    cases = load(root / "cases.json")
    require(
        len(cases) == 4200
        and digest(cases) == lock["cases"]
        and all(re.fullmatch("[0-9a-f]{32}", t) for t in cases),
        "case drift",
    )
    return lock, cases


def seal(lock, decisions):
    return {
        "lock": digest(lock),
        "predictions": digest(
            {
                tag: [digest(a), digest(b), vote]
                for tag, (a, b, vote) in decisions.items()
            }
        ),
    }
