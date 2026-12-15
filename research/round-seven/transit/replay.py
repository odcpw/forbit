"""Rebuild the original K2 challenge offline and optionally repeat the CUDA search."""

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import load, require, save, sha
from trial import digest, enroll, scenes, sources


def reproduce(old, six, work, station):
    lock = load(HERE / "lock.json")
    require(sources() == lock["sources"], "frozen method changed")
    seeds = load(work / "draws.json")
    require(digest(seeds) == lock["draws"], "different random draws")
    rows, admission = enroll(old, six, work)
    # Campaign keys were integers in the original process, strings on disk.
    # Compare after the same JSON conversion. Do not change the trial or hashes.
    require(json.loads(json.dumps(admission)) == lock["admission"], "admission drift")
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        folder = Path(tmp)
        data = folder / "inputs"
        data.mkdir()
        cases = {}
        labels = []
        for seed, (campaign, _, time, flux, _) in zip(seeds, rows, strict=True):
            truth, kind, arrays = scenes(time, flux, seed)
            tags = []
            for index, series in enumerate(arrays):
                tag = sha(f"{seed}/{index}".encode())[:32]
                path = data / (tag + ".npz")
                np.savez(path, t=time, y=series)
                cases[tag] = sha(path.read_bytes())
                tags.append(tag)
            labels.append([campaign, kind, truth, tags])
        require(
            len(cases) == 4200
            and digest(cases) == lock["cases"]
            and digest(sorted(labels)) == lock["labels"],
            "array or truth drift",
        )
        print("All inputs and assignments regenerated", flush=True)
        if station:
            save(folder / "cases.json", cases)
            save(folder / "lock.json", lock)
            subprocess.run(
                [
                    sys.executable,
                    "-BI",
                    str(HERE / "search.py"),
                    str(folder),
                    "--station",
                    str(station),
                ],
                check=True,
            )
            require(
                load(folder / "sealed.json") == load(HERE / "sealed.json"),
                "CUDA decisions changed",
            )
            print("Search replay matched")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("old", type=Path)
    p.add_argument("six", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("--station", type=Path)
    args = p.parse_args()
    os.umask(0o077)
    reproduce(args.old, args.six, args.work, args.station)
