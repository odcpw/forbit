"""One frozen search for all methods. No assignments or future visits are read."""

import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(1, str(HERE.parents[1] / "round-nine/trial"))
from common9 import save
from run import candidate, measure

# isort: split
from frozen import N, digest, load, methods, require, seal, sha
from rotation10 import support


def search(folder, station):
    lock = load(folder / "lock.json")
    cases = load(folder / "cases.json")
    require(
        lock == load(HERE / "lock.json") and lock["methods"] == methods(),
        "unregistered code or inputs",
    )
    require(
        len(cases) == 4 * N
        and digest(cases) == lock["cases"]
        and all(re.fullmatch("[a-f0-9]{32}", k) for k in cases),
        "case drift",
    )
    require(
        not (folder / "predictions.json").exists()
        and not (folder / "seal.json").exists(),
        "already scored",
    )
    scan = candidate.gpu_driver(station.resolve())

    def score(token):
        path = folder / "inputs" / (token + ".npz")
        require(sha(path.read_bytes()) == cases[token], "corrupt case")
        with np.load(path, allow_pickle=False) as doc:
            t, y = doc["t"], doc["y"]
        _, pair, tied = measure(t, y, scan)
        return [pair, tied, support(t, y, pair) if pair else False]

    answers = {}
    with ThreadPoolExecutor(5) as pool:
        for tag, result in zip(cases, pool.map(score, cases), strict=True):
            answers[tag] = result
            if len(answers) % 350 == 0:
                print("Scored", len(answers), flush=True)
    require(lock["methods"] == methods(), "source drift")
    save(folder / "predictions.json", answers)
    commitment = seal(lock, answers)
    save(folder / "seal.json", commitment)
    print("Sealed", digest(commitment), flush=True)


if __name__ == "__main__":
    os.umask(0o077)
    search(Path(sys.argv[1]), Path(sys.argv[2]))
