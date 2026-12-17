"""Build clock-free blinded inputs on the operator host, after freeze."""

import argparse
import re
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "joint17")]
import inject
from freeze import LOCK, check, read, sha, write
from roster import enroll, roster

FIELDS = ("t", "y", "e", "sap", "q")


def build(job):
    # Use the previous injection recipe verbatim in private staging. Transfer
    # only the five observation arrays, never its nominal period/epoch/width.
    i, k, seed, work, expected = job
    answer, batch = inject.build(
        (i, k, seed, work / "cache" / (k + ".fits"), work / "staging", expected)
    )
    for token, fingerprint in batch.items():
        if fingerprint is None:
            continue
        src = work / "staging" / (token + ".npz")
        dest = work / "packet" / src.name
        with np.load(src, allow_pickle=False) as data, dest.open("xb") as handle:
            np.savez(handle, **{name: data[name] for name in FIELDS})
        batch[token] = sha(dest)
        src.unlink()
    return answer, batch


def prepare(work):
    lock = check()
    if sha(work / "acquisition.json") != lock["acquisition"]:
        raise ValueError("wrong intake")
    physical = work / "physical"
    if sha(physical / "receipt.json") != lock["references"]:
        raise ValueError("reference receipt changed")
    selected = roster("verify", work)
    seed = (work / "seed").read_bytes()
    observations = read(work / "acquisition.json")
    packet = work / "packet"
    packet.mkdir(mode=0o700)
    (work / "staging").mkdir(mode=0o700)
    jobs = [
        (i, k, seed, work, h)
        for i, (k, h) in enumerate(zip(selected, observations, strict=True))
    ]
    answers, tasks = [], {}
    # The queue rotation is committed before seeing forecasts. No hosts
    # compete with copies of themselves within any one review round.
    order = sorted(selected, key=lambda k: enroll.key(seed, "queue/" + k))
    with ProcessPoolExecutor(3) as pool:
        for i, (answer, batch) in enumerate(pool.map(build, jobs)):
            answer["rotation"] = order.index(selected[i]) % len(inject.ARMS)
            answers.append(answer)
            tasks.update(batch)
    if len(tasks) != 7 * len(selected):
        raise ValueError("duplicate injection")
    extra = read(physical / "packet/tasks.json")
    if (
        tasks.keys() & extra.keys()
        or extra.keys() != read(physical / "key.json").keys()
    ):
        raise ValueError("invalid reference set")
    for token, h in extra.items():
        if not re.fullmatch("[0-9a-f]{64}", token):
            raise ValueError("invalid reference name")
        if h is not None:
            dest = packet / (token + ".npz")
            shutil.copyfile(physical / "packet" / dest.name, dest)
            if sha(dest) != h:
                raise ValueError("reference packet changed")
    tasks.update(extra)
    write(work / "answers.json", answers)
    write(packet / "tasks.json", tasks)
    write(
        packet / "receipt.json",
        {
            "answers": sha(work / "answers.json"),
            "reference_key": sha(physical / "key.json"),
            "lock": sha(LOCK),
            "tasks": sha(packet / "tasks.json"),
        },
    )
    print(
        "Total slots", len(tasks), "inputs", sum(x is not None for x in tasks.values())
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("work", type=Path)
    prepare(parser.parse_args().work.resolve())
