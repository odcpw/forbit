"""Single-use private trial, plus deterministic replay with the original seeds."""

import argparse
import csv
import hashlib
import json
import os
import platform
import secrets
import subprocess
import sys
import tempfile
from pathlib import Path

import astropy
import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "round-three/blind")]
from design import PER_RUN, RUNS, require
from enroll import enroll
from expand import load, lock, sha
from population import extract, scenes
from validate import COLUMNS, digest, evaluate, files


def write(path, data):
    with path.open("x") as fp:
        json.dump(data, fp, sort_keys=True, allow_nan=False, indent=2)
        fp.write("\n")


def generate(prior, work, folder, replay=None):
    require(not folder.exists(), "no second generation")
    frozen = files()
    admission, hosts = enroll(prior, work)
    folder.mkdir(mode=0o700)
    data = folder / "inputs"
    data.mkdir()
    # Secrets stay outside the directory given to the anonymous scorer.
    key = work / "draws.json"
    if replay is None:
        seeds = [secrets.token_hex(32) for _ in hosts]
        write(key, seeds)
    else:
        seeds = load(key)
        require(digest(seeds) == replay["seeds"], "wrong replay seeds")
    require(
        len(seeds) == len(set(seeds)) == len(RUNS) * PER_RUN,
        "dependent or missing seed",
    )
    labels, cases = [], {}
    for (row, source), seed in zip(hosts, seeds, strict=True):
        require(sha(source) == row["sha256"], "background changed")
        generator = scenes(int(seed, 16), *extract(source))
        tags = []
        for kind in ("natural_single", "natural_pair"):
            label, arrays = next(generator)
            require(label == kind, "unexpected scene")
            tag = hashlib.sha256((seed + kind).encode()).hexdigest()[:32]
            require(tag not in cases, "tag collision")
            path = data / (tag + ".npz")
            np.savez(path, **arrays)
            cases[tag] = sha(path)
            tags.append(tag)
        labels.append([row["run"], *tags])
    require(files() == frozen, "method changed during generation")
    commitment = {
        "admission": admission,
        "files": frozen,
        "labels": digest(sorted(labels)),
        "cases": digest(cases),
        "seeds": digest(seeds),
        "roster": digest([[r["run"], r["sha256"]] for r, _ in hosts]),
        "versions": [
            platform.python_version(),
            np.__version__,
            scipy.__version__,
            astropy.__version__,
        ],
    }
    if replay is not None:
        require(commitment == replay, "regeneration changed")
    write(folder.parent / "labels.json", sorted(labels))
    write(folder / "cases.json", cases)
    write(folder / "lock.json", commitment)
    print("Inputs and labels committed", digest(commitment))


def reveal(folder):
    commitment = load(folder / "lock.json")
    seal = load(folder / "sealed.json")
    votes = load(folder / "decisions.json")
    require(
        digest(commitment) == seal["lock"]
        and digest(votes) == seal["votes"]
        and commitment["files"] == files(),
        "decisions or code changed",
    )
    cases = load(folder / "cases.json")
    require(
        digest(cases) == commitment["cases"] and set(votes) == set(cases),
        "unmatched decisions",
    )
    labels = load(folder.parent / "labels.json")
    require(digest(labels) == commitment["labels"], "label commitment mismatch")
    with (folder / "votes.tsv").open("x") as fp:
        writer = csv.writer(fp, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        for run, a, b in labels:
            writer.writerow([run, a, b, votes[a], votes[b]])
    result = evaluate(folder)
    write(folder / "result.json", result)
    print(json.dumps(result["omit"]["none"], indent=2))
    print("All conditions passed", result["mechanism_passed"])


def replay(prior, work):
    require(evaluate(HERE) == load(HERE / "result.json"), "published votes changed")
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        folder = Path(tmp) / "anonymous"
        generate(prior, work, folder, load(HERE / "lock.json"))
        subprocess.run(
            [sys.executable, "-BI", str(HERE / "score.py"), str(folder)], check=True
        )
        reveal(folder)
        for name in ("lock.json", "sealed.json", "votes.tsv", "result.json"):
            require(sha(folder / name) == sha(HERE / name), "replay mismatch")
    print("Full private replay matched")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=["generate", "reveal", "replay"])
    p.add_argument("prior", type=Path)
    p.add_argument("work", type=Path)
    a = p.parse_args()
    os.umask(0o077)
    with lock(a.work):
        if a.stage == "generate":
            generate(a.prior, a.work, a.work / "anonymous")
        elif a.stage == "reveal":
            reveal(a.work / "anonymous")
        else:
            replay(a.prior, a.work)
