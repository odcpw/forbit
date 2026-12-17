"""Extend the frozen experiment with three challenge tracks and three tests."""

import argparse
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "lattice")]
import cards
from binaries import panel
from challenges import CHALLENGES, build_all, inject
from draw import custody, enroll, read, roster, sha, write

LOCK = HERE / "lock.json"
SOURCES = (
    "draw.py",
    "enrollment.json",
    "Enrollment.md",
    "binaries.py",
    "references.json",
    "Binaries.md",
    "../lattice/lock.json",
    "Protocol.md",
    "Methods.md",
    "challenges.py",
    "bind.py",
    "shortguard.py",
    "Short.md",
    "parity.py",
    "Parity.md",
    "noiseguard.py",
    "Background.md",
    "score_rivals.py",
    "assess.py",
    "compare.py",
)


def sources():
    return {name: sha(HERE / name) for name in SOURCES}


def check(station=None):
    custody.check(station)
    lock = read(LOCK)
    if lock["sources"] != sources():
        raise ValueError("changed test protocol")
    return lock


def intake(work):
    selected = roster("verify", work)
    if (
        selected != enroll.select(work, (work / "seed").read_bytes())[0]
        or len(read(work / "acquisition.json")) != enroll.N
    ):
        raise ValueError("selection changed")
    real = work / "real"
    if read(real / "commitment.json") != read(HERE / "references.json"):
        raise ValueError("changed references")
    panel("verify", real)
    return {
        "sources": sources(),
        "acquisition": sha(work / "acquisition.json"),
        "references": sha(real / "receipt.json"),
        "slots": (len(inject.ARMS) + len(CHALLENGES)) * enroll.N
        + len(read(real / "key.json")),
    }


def groups(work):
    return {**read(work / "real/key.json"), **read(work / "challenges.json")}


def receipt(work):
    files = {
        "tasks": "packet/tasks.json",
        "reference_key": "real/key.json",
        "answers": "answers.json",
        "challenges": "challenges.json",
    }
    return {
        "lock": sha(LOCK),
        "design": cards.design(
            read(work / "answers.json"), groups(work), read(work / "packet/tasks.json")
        ),
        **{k: sha(work / f) for k, f in files.items()},
    }


def prepare(work):
    lock = check()
    if lock != intake(work):
        raise ValueError("input lock")
    packet = work / "packet"
    packet.mkdir(mode=0o700)
    (work / "staging").mkdir(mode=0o700)
    selected = roster("verify", work)
    seed = (work / "seed").read_bytes()
    order = sorted(selected, key=lambda k: enroll.key(seed, "queue/" + k))
    jobs = [
        (i, k, seed, work, h)
        for i, (k, h) in enumerate(
            zip(selected, read(work / "acquisition.json"), strict=True)
        )
    ]
    answers, tasks, challenge = [], {}, {}
    with ProcessPoolExecutor(3) as pool:
        for i, (answer, batch, extra) in enumerate(pool.map(build_all, jobs)):
            answer["rotation"] = order.index(selected[i]) % len(inject.ARMS)
            answers.append(answer)
            tasks.update(batch)
            challenge.update(extra)
    real = work / "real/packet"
    for token, digest in read(real / "tasks.json").items():
        if digest is not None:
            path = packet / (token + ".npz")
            shutil.copyfile(real / path.name, path)
            if sha(path) != digest:
                raise ValueError("reference transfer")
        tasks[token] = digest
    if len(tasks) != lock["slots"]:
        raise ValueError("task collision")
    write(work / "answers.json", answers)
    write(work / "challenges.json", challenge)
    write(packet / "tasks.json", tasks)
    write(packet / "receipt.json", receipt(work))
    print("Slots", len(tasks), "inputs", sum(h is not None for h in tasks.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["freeze", "prepare"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    if args.action == "freeze":
        write(LOCK, intake(args.work.resolve()))
    else:
        prepare(args.work.resolve())
