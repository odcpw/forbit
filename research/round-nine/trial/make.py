"""One-use custodian. Keep all target IDs, draws and observations outside Git."""

import argparse
import os
import secrets
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common9 import BASE, digest, load, methods, require, save, sha
from design import plan
from prepare import D, prepare

sys.path.insert(0, str(BASE / "round-seven/transit"))
import trial


def generate(root, folder, replay=False):
    frozen = methods()
    require(plan()["joint_floor"] >= 0.9, "power gate")
    trial.DT = trial.population.D = D
    packet = root / "packet"
    if replay:
        rows, admission = prepare(root / "blind", folder / "rebuilt")
        packet = folder / "rebuilt"
    else:
        rows, admission = prepare(root / "blind", packet)
    seeds = root / "draws.json"
    if not replay:
        save(seeds, [secrets.token_hex(32) for _ in rows])
    draws = load(seeds)
    require(len(draws) == len(set(draws)) == 1050, "different draws")
    folder.mkdir(exist_ok=True)
    for name in ("early", "future"):
        (folder / name).mkdir()
    cases = {}
    labels = []
    for (c, _, _, t, y, split), key in zip(rows, draws, strict=True):
        truth, kind, ys = trial.scenes(t, y, key)
        tags = []
        for i, signal in enumerate(ys):
            tag = sha(f"{key}/{i}".encode())[:32]
            require(tag not in cases, "duplicate key")
            tags.append(tag)
            cases[tag] = []
            for name, ix in (
                ("early", slice(None, split)),
                ("future", slice(split, None)),
            ):
                path = folder / name / (tag + ".npz")
                np.savez(path, t=t[ix], y=signal[ix])
                os.utime(path, (946684800, 946684800))
                cases[tag].append(sha(path.read_bytes()))
        labels.append([c, kind, truth, tags])
    lock = {
        "admission": admission,
        "methods": frozen,
        "seeds": digest(draws),
        "cases": digest(cases),
        "labels": digest(sorted(labels)),
        "roster": digest([[c, tic, raw] for c, tic, raw, *_ in rows]),
        "products": digest(load(packet / "inventory.json")),
        "prepared": digest(load(packet / "files.json")),
    }
    require(
        frozen == methods() and (not replay or load(HERE / "lock.json") == lock),
        "generation drift",
    )
    save(folder / "cases.json", cases)
    save(folder / "lock.json", lock)
    if not replay:
        save(root / "labels.json", sorted(labels))
    print("Reconstructed" if replay else "Frozen", digest(lock), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=("generate", "replay"))
    p.add_argument("root", type=Path)
    args = p.parse_args()
    os.umask(0o077)
    require(
        not args.root.resolve().is_relative_to(BASE.parent), "private storage required"
    )
    if args.mode == "generate":
        require(not (args.root / "draws.json").exists(), "no reroll")
        generate(args.root, args.root / "anonymous")
    else:
        with tempfile.TemporaryDirectory(dir=args.root) as d:
            generate(args.root, Path(d), True)
