"""Bind the analysis, legacy comparator and station replay implementation."""

import hashlib
import json
from pathlib import Path

import astropy
import numpy
import scipy

HERE = Path(__file__).resolve().parent
SOURCES = (
    "enrollment.json",
    "enroll.py",
    "Protocol.md",
    "Methods.md",
    "model.py",
    "inject.py",
    "measure.py",
    "judge.py",
    "power.py",
    "integrity.py",
    "../harmonic/diagnostic.py",
    "../harmonic/prepare.py",
    "../harmonic/score.py",
)
STATION = (
    "station/common.py",
    "station/screen.py",
    "station/gpu.py",
    "station/fold.cu",
    "engine/transit.py",
    "fnp/fnp_python/__init__.py",
    "fnp/fnp_python/*.so",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def runtime(root):
    sources = {}
    for name in STATION:
        (path,) = root.glob(name)
        sources[name] = sha(path)
    return sources


def check(station=None):
    receipt = json.loads((HERE / "lock.json").read_bytes())
    if receipt["sources"] != {p: sha(HERE / p) for p in SOURCES}:
        raise ValueError("Frozen sources changed")
    if station is not None and runtime(station) != receipt["station"]:
        raise ValueError("Installed station differs from frozen analysis")
    if receipt["versions"] != versions():
        raise ValueError("Dependency versions changed")


def versions():
    return {m.__name__: m.__version__ for m in (astropy, numpy, scipy)}


if __name__ == "__main__":
    import sys

    if sys.argv[1] == "station":
        print(json.dumps(runtime(Path(sys.argv[2]))))
    elif sys.argv[1] == "freeze":
        lock = {
            "station": json.loads(Path(sys.argv[2]).read_bytes()),
            "sources": {p: sha(HERE / p) for p in SOURCES},
            "versions": versions(),
        }
        with (HERE / "lock.json").open("x") as f:
            print(json.dumps(lock, sort_keys=True, indent=2), file=f)
