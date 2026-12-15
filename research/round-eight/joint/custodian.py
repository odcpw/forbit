"""A single key for a new K2 experiment. Replays always use the original draws."""

import argparse
import os
import secrets
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cohort import enroll
from trial import scenes

# isort: split
from design import plan
from record import digest, load, require, save, sha, sources


def generate(roots, output, replay):
    work = roots[-1] / "joint"
    frozen = sources()
    rows, admission = enroll(*roots)
    require(plan()["joint_floor"] >= 0.90, "insufficient conditional power")
    seedfile = work / "draws.json"
    if not replay:
        with seedfile.open("x") as f:
            import json

            json.dump([secrets.token_hex(32) for _ in rows], f)
    seeds = load(seedfile)
    require(len(seeds) == len(set(seeds)) == 1050, "bad draws")
    (output / "inputs").mkdir(parents=True)
    cases = {}
    labels = []
    for (c, _, t, y, _), seed in zip(rows, seeds, strict=True):
        truth, kind, arrays = scenes(t, y, seed)
        tags = []
        for i, v in enumerate(arrays):
            tag = sha(f"{seed}/{i}".encode())[:32]
            require(tag not in cases, "tag collision")
            path = output / "inputs" / (tag + ".npz")
            np.savez(path, t=t, y=v)
            tags.append(tag)
            cases[tag] = sha(path.read_bytes())
        labels.append([c, kind, truth, tags])
    lock = {
        "sources": frozen,
        "admission": admission,
        "draws": digest(seeds),
        "labels": digest(sorted(labels)),
        "cases": digest(cases),
    }
    require(
        sources() == frozen and (not replay or load(HERE / "lock.json") == lock),
        "input drift",
    )
    save(output / "cases.json", cases)
    save(output / "lock.json", lock)
    if not replay:
        save(work / "labels.json", sorted(labels))
    print("Verified inputs", digest(lock), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=["generate", "replay"])
    p.add_argument("roots", type=Path, nargs=4)
    p.add_argument("--station", type=Path)
    args = p.parse_args()
    os.umask(0o077)
    home = args.roots[-1] / "joint"
    require(
        not home.resolve().is_relative_to(HERE.parents[2]), "private directory required"
    )
    if args.stage == "generate":
        require(args.station is None, "seal cases first")
        generate(args.roots, home / "anonymous", False)
    else:
        with tempfile.TemporaryDirectory(dir=home) as temp:
            generate(args.roots, Path(temp), True)
            if args.station:
                subprocess.run(
                    [
                        sys.executable,
                        "-BI",
                        str(HERE / "detector.py"),
                        temp,
                        str(args.station),
                    ],
                    check=True,
                )
                require(
                    load(Path(temp) / "sealed.json") == load(HERE / "sealed.json"),
                    "different decisions",
                )
                print("All search decisions reproduced")
