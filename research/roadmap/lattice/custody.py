"""Bind the new observations, unchanged controls, policies and evaluation."""

import argparse
import re
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "competing")]

from cards import design
from package import build, inject
from population import enroll, freeze, read, roster, sha, write

LOCK = HERE / "lock.json"
SOURCES = (
    "cards.py",
    "population.py",
    "Enrollment.md",
    "enrollment.json",
    "references.json",
    "physical.py",
    "Physical.md",
    "Protocol.md",
    "Methods.md",
    "Generation.md",
    "Priority.md",
    "priority.py",
    "generate.py",
    "custody.py",
    "experiment.py",
    "recount.py",
    "allocation.py",
    "../competing/lock.json",
)


def sources():
    return {name: sha(HERE / name) for name in SOURCES}


def check(station=None):
    freeze.check(station)
    lock = read(LOCK)
    if lock["sources"] != sources():
        raise ValueError("changed analysis")
    return lock


def intake(work):
    import physical

    selected = roster("verify", work)
    if selected != enroll.select(work, (work / "seed").read_bytes())[0]:
        raise ValueError("selection changed")
    if len(read(work / "acquisition.json")) != enroll.N:
        raise ValueError("wrong intake size")
    real = work / "real"
    if read(real / "commitment.json") != read(HERE / "references.json"):
        raise ValueError("wrong reference commitment")
    physical.verify(real)
    extra = read(real / "packet/tasks.json")
    if extra.keys() != read(real / "key.json").keys():
        raise ValueError("wrong reference set")
    return {
        "sources": sources(),
        "acquisition": sha(work / "acquisition.json"),
        "references": sha(real / "receipt.json"),
        "slots": len(inject.ARMS) * len(selected) + len(extra),
    }


def receipt(work):
    return {
        "design": design(
            read(work / "answers.json"),
            read(work / "real/key.json"),
            read(work / "packet/tasks.json"),
        ),
        "tasks": sha(work / "packet/tasks.json"),
        "lock": sha(LOCK),
        "answers": sha(work / "answers.json"),
        "reference_key": sha(work / "real/key.json"),
    }


def prepare(work):
    lock = check()
    if lock != intake(work):
        raise ValueError("intake changed")
    packet = work / "packet"
    packet.mkdir(mode=0o700)
    (work / "staging").mkdir(mode=0o700)
    selected = roster("verify", work)
    seed = (work / "seed").read_bytes()
    order = sorted(selected, key=lambda k: enroll.key(seed, "queue/" + k))
    jobs = [
        (i, k, seed, work, digest)
        for i, (k, digest) in enumerate(
            zip(selected, read(work / "acquisition.json"), strict=True)
        )
    ]
    answers, tasks = [], {}
    with ProcessPoolExecutor(3) as pool:
        for i, (answer, batch) in enumerate(pool.map(build, jobs)):
            answer["rotation"] = order.index(selected[i]) % len(inject.ARMS)
            answers.append(answer)
            tasks.update(batch)
    real = work / "real/packet"
    for token, digest in read(real / "tasks.json").items():
        if not re.fullmatch("[0-9a-f]{64}", token):
            raise ValueError("invalid token")
        if digest is not None:
            path = packet / (token + ".npz")
            shutil.copyfile(real / path.name, path)
            if sha(path) != digest:
                raise ValueError("reference photometry changed")
        tasks[token] = digest
    if len(tasks) != lock["slots"]:
        raise ValueError("task collision")
    write(work / "answers.json", answers)
    write(packet / "tasks.json", tasks)
    write(packet / "receipt.json", receipt(work))
    print(
        "Total slots", len(tasks), "inputs", sum(d is not None for d in tasks.values())
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["freeze", "prepare"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    if args.action == "freeze":
        write(LOCK, intake(work))
    else:
        prepare(work)
