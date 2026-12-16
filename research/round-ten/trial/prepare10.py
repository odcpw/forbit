"""Private custodian. Rebuild admissions in order and prevent replacement draws."""

import argparse
import os
import secrets
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(1, str(HERE.parents[1] / "round-nine/trial"))
from archive10 import START, select
from common9 import save
from frozen import NINE, PER_GROUP, N, digest, floor, load, methods, require, sha
from prepare import D, exposure

sys.path.insert(0, str(NINE.parent / "round-seven/transit"))
import trial


def admitted(work):
    doc = load(work / "archive.json")
    require(select(work) == doc, "archive drift")
    counts = Counter()
    held = Counter()
    stars = []
    seen = set()
    for (c, k, names, first), second in zip(doc["rows"], doc["second"], strict=True):
        if not second:
            held["missing"] += 1
            continue
        segments = [
            exposure(work / "fits" / name, c + i, k, h)
            for i, (name, h) in enumerate(zip(names, (first, second), strict=True))
        ]
        if any(x is None for x in segments):
            held["sampling"] += 1
            continue
        if counts[c] >= PER_GROUP:
            held["surplus"] += 1
            continue
        t, y = map(np.concatenate, zip(*segments, strict=True))
        t = t - t[0]
        key = sha(y.tobytes())
        require(
            np.all(np.diff(t) > 0.99 * D) and key not in seen,
            "invalid or repeated data",
        )
        seen.add(key)
        counts[c] += 1
        stars.append((c, k, t, y))
    print("Counts", dict(counts), dict(held), flush=True)
    require(
        counts == dict.fromkeys(START, PER_GROUP) and len({x[1] for x in stars}) == N,
        "incomplete enrollment",
    )
    return stars, {
        "entered": {str(k): v for k, v in counts.items()},
        "held": dict(held),
        "first": len(doc["first"]),
        "second": len(doc["second"]),
    }


def generate(root, folder, replay):
    require(floor() >= 0.9, "design floor")
    source = methods()
    rows, admission = admitted(root / "blind")
    keys = root / "draws.json"
    if not replay:
        save(keys, [secrets.token_hex(32) for _ in rows])
    draws = load(keys)
    require(len(draws) == len(set(draws)) == N, "missing or repeated draws")
    inputs = folder / "inputs"
    inputs.mkdir(parents=True)
    trial.DT = trial.population.D = D
    cases = {}
    labels = []
    for (c, _, t, y), key in zip(rows, draws, strict=True):
        truth, kind, signals = trial.scenes(t, y, key)
        tags = []
        for j, signal in enumerate(signals):
            token = sha(f"{key}/{j}".encode())[:32]
            require(token not in cases, "duplicate")
            path = inputs / (token + ".npz")
            np.savez(path, t=t, y=signal)
            os.utime(path, (946684800, 946684800))
            cases[token] = sha(path.read_bytes())
            tags.append(token)
        labels.append([c, kind, truth, tags])
    lock = {
        "methods": source,
        "admission": admission,
        "archive": sha((root / "blind/archive.json").read_bytes()),
        "roster": digest([[c, k] for c, k, *_ in rows]),
        "cases": digest(cases),
        "labels": digest(sorted(labels)),
        "draws": digest(draws),
    }
    require(
        source == methods() and (not replay or lock == load(HERE / "lock.json")),
        "changed method or data",
    )
    save(folder / "lock.json", lock)
    save(folder / "cases.json", cases)
    if not replay:
        save(root / "labels.json", sorted(labels))
    print("Rebuilt" if replay else "Sealed", digest(lock), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["generate", "replay"])
    parser.add_argument("root", type=Path)
    a = parser.parse_args()
    os.umask(0o077)
    require(
        not a.root.resolve().is_relative_to(HERE.parents[2]), "private folder required"
    )
    if a.mode == "generate":
        require(not (a.root / "draws.json").exists(), "no rerolls")
        generate(a.root, a.root / "anonymous", False)
    else:
        with tempfile.TemporaryDirectory(dir=a.root) as folder:
            generate(a.root, Path(folder), True)
