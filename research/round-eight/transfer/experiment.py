"""One-use TESS transfer of the fixed-clock CoRoT comparison."""

import argparse
import os
import secrets
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path[:0] = [str(HERE), str(BASE / "round-six/transit")]
import score
import trial
import validate
from archive import RUNS, D, admit
from design import PER_RUN
from expand import lock
from spoc import load, require, sha, write
from standalone import base, ref
from validate import digest

# Set the exposure duration at module load, including for spawned scoring workers.
base.D = ref.CADENCE = D


def sources():
    old = validate.files()
    require(
        old == load(BASE / "round-six/transit/lock.json")["files"],
        "CoRoT method changed",
    )
    public = {
        f: sha((HERE / f).read_bytes())
        for f in ("Protocol.md", "spoc.py", "archive.py", "experiment.py")
    }
    return {"files": old, "transfer": public}


def generate(work, directory, replay=False):
    import population

    frozen = sources()
    hosts, admission = admit(work)
    seeds = work / "draws.json"
    if not replay:
        write(seeds, [secrets.token_hex(32) for _ in hosts])
    draws = load(seeds)
    require(len(draws) == len(set(draws)) == len(hosts), "wrong draws")
    data = directory / "anonymous"
    folder = data / "inputs"
    folder.mkdir(parents=True, exist_ok=False)
    labels, cases = [], {}
    # Keep all simulator parameters measured in exposures at the TESS bin duration.
    population.D = D
    with tempfile.TemporaryDirectory(dir=directory) as scratch:
        for seed, (run, _, _, t, y) in zip(draws, hosts, strict=True):
            scenes = population.scenes(int(seed, 16), t, y)
            tags = []
            for kind in ("natural_single", "natural_pair"):
                tag = digest([kind, seed])[:32]
                label, series = next(scenes)
                require(tag not in cases and label == kind, "invalid scene")
                path = Path(scratch) / (tag + ".npz")
                np.savez(path, **series)
                cases[tag] = sha(path.read_bytes())
                tags.append(tag)
            labels.append([run, *tags])
        for source in sorted(Path(scratch).iterdir()):
            dest = folder / source.name
            dest.write_bytes(source.read_bytes())
            os.utime(dest, (946684800, 946684800))
    record = frozen | {
        "admission": admission,
        "seeds": digest(draws),
        "cases": digest(cases),
        "roster": digest([[run, k, h] for run, k, h, _, _ in hosts]),
        "labels": digest(sorted(labels)),
        "production_eligible": False,
    }
    require(
        sources() == frozen and (not replay or record == load(HERE / "lock.json")),
        "trial drift",
    )
    write(directory / "labels.json", sorted(labels))
    write(data / "cases.json", cases)
    write(data / "lock.json", record)
    print("Committed inputs", digest(record), flush=True)


def check(folder):
    original = load(HERE / "lock.json")
    require(
        load(folder / "lock.json") == original
        and all(original[k] == v for k, v in sources().items())
        and original["admission"]["entered"] == dict.fromkeys(RUNS, PER_RUN)
        and original["production_eligible"] is False,
        "wrong lock or method",
    )
    validate.RUNS = RUNS


def verify():
    check(HERE)
    result = validate.evaluate(HERE)
    require(result == load(HERE / "result.json"), "public result differs")
    print(
        "Verified 2,100 decisions and seven sector omissions. Fixed-clock mechanism passed",
        result["mechanism_passed"],
    )


def replay(work):
    verify()
    with tempfile.TemporaryDirectory(dir=work) as d:
        root = Path(d)
        generate(work, root, replay=True)
        for stage in ("score", "open"):
            subprocess.run(
                [
                    sys.executable,
                    "-BI",
                    str(Path(__file__).resolve()),
                    stage,
                    str(root / "anonymous"),
                ],
                check=True,
            )
        for n in ("lock.json", "sealed.json", "votes.tsv", "result.json"):
            require(
                (root / "anonymous" / n).read_bytes() == (HERE / n).read_bytes(),
                "divergent replay",
            )
    print("Matched all inputs, votes and decisions.")


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="stage", required=True)
    sub.add_parser("verify")
    for kind in ("admit", "generate", "score", "open", "replay"):
        sub.add_parser(kind).add_argument("folder", type=Path)
    args = p.parse_args()
    if args.stage == "verify":
        verify()
        return
    folder = args.folder.resolve()
    with lock(folder):
        if args.stage == "admit":
            admit(folder)
        elif args.stage == "generate":
            generate(folder, folder)
        elif args.stage == "replay":
            replay(folder)
        else:
            check(folder)
            if args.stage == "score":
                score.score(folder)
            else:
                require(
                    load(folder / "sealed.json") == load(HERE / "sealed.json"),
                    "wrong decision seal",
                )
                trial.reveal(folder)


if __name__ == "__main__":
    main()
