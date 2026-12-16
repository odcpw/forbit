"""Run only on an anonymous packet. No catalogue, identifiers, intervention flags or periods."""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from clocks import measure
from prepare import HERE, digest, load, require, sources, write


def one(task):
    folder, token, expected = task
    if not expected:
        return None
    file = folder / (token + ".npy")
    require(digest(file) == expected, "changed task")
    return measure(*np.load(file, allow_pickle=False))


def predict(folder, jobs):
    receipt = load(folder / "receipt.json")
    require(
        receipt["lock"] == digest(HERE / "lock.json")
        and load(HERE / "lock.json")["sources"] == sources()
        and receipt["tasks"] == digest(folder / "tasks.json"),
        "bad manifest",
    )
    tasks = load(folder / "tasks.json")
    require(len(tasks) == receipt["submitted"], "missing task")
    with ProcessPoolExecutor(jobs) as pool:
        results = pool.map(one, ((folder, k, v) for k, v in tasks.items()), chunksize=3)
        rows = dict(zip(tasks, results, strict=True))
    write(folder / "predictions.json", rows)
    return dict(receipt=receipt, predictions=digest(folder / "predictions.json"))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("packet", type=Path)
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    print(predict(args.packet, args.jobs))
