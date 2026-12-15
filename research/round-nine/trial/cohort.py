"""Selection uses common-sector identifiers, positions and cadence masks only."""

import os
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from triples import BASE, choice

# isort: split
from archive import vectors
from spoc import load, require, retrieve, sha, write

LIMIT = 175


def freeze(work, eight):
    old = eight / "transfer"
    mask = load(old / "mask.json")
    require(
        sha((old / "mask.json").read_bytes())
        == load(BASE / "round-eight/transfer/lock.json")["admission"]["mask"],
        "old mask",
    )
    hist = load(work.parent / "history.json")
    ids = set(mask["ids"]) | set(map(int, hist["ids"]))
    positions = (
        mask["positions"] + hist["previous"] + hist["current"] + hist["reserved"]
    )
    for row in load(old / "selection.json")["rows"]:
        ids.add(int(row[1]))
    for folder, n in [(old, 1316), (eight / "joint", 1715)]:
        paths = sorted((folder / "fits").glob("*.fits"))
        require(len(paths) == n, "incomplete ledger")
        for path in paths:
            h = fits.getheader(path)
            positions.append([h["RA_OBJ"], h["DEC_OBJ"]])
    fields = mask["fields"] + [
        v[:2] for v in load(work.parent / "motion/recent.json")["used"]
    ]
    write(
        work / "exclude.json",
        {
            "positions": positions,
            "fields": fields,
            "ids": sorted(ids),
            "kepler": sha((work / "kepler.json").read_bytes()),
        },
    )


def select(work, rows, live=False):
    exclusions = load(work / "exclude.json")
    require(
        sha((work / "kepler.json").read_bytes()) == exclusions["kepler"], "changed mask"
    )
    sky = cKDTree(vectors(exclusions["positions"] + load(work / "kepler.json")))
    fields = cKDTree(vectors(exclusions["fields"]))
    ids = set(exclusions["ids"])
    pole = np.array([0, -np.sin(np.radians(23.439)), np.cos(np.radians(23.439))])
    seen, counts = [], Counter()
    for sector, k, names in rows:
        if counts[sector] >= LIMIT:
            continue
        path = work / "fits" / names[0]
        if live:
            while not path.exists() and not (work / "first.done").exists():
                time.sleep(2)
        if not path.exists():
            continue
        h = fits.getheader(path)
        require(int(k) == h["TICID"] and sector == h["SECTOR"], "wrong identity")
        v = vectors([[h["RA_OBJ"], h["DEC_OBJ"]]])[0]
        if int(k) in ids or v @ pole <= np.sin(np.radians(15)):
            continue
        if sky.query(v)[0] <= 2 * np.sin(np.radians(0.05)) or fields.query(v)[
            0
        ] <= 2 * np.sin(np.radians(0.2)):
            continue
        if seen and np.any(np.array(seen) @ v >= np.cos(np.radians(0.05))):
            continue
        ids.add(int(k))
        seen.append(v)
        counts[sector] += 1
        yield sector, k, names
    print("Sky eligibility", dict(counts), flush=True)


def complete(work):
    rows = choice(work)
    receipts = []
    selected = []
    with ThreadPoolExecutor(7) as pool:
        tasks = []
        for c, k, names in select(work, rows, True):
            selected.append([c, k, names])
            tasks.extend([(work, (c + i, k, names[i])) for i in (1, 2)])
            if len(tasks) >= 42:
                result = list(pool.map(retrieve, tasks))
                require(result.count(None) < 8, "check archive")
                receipts.extend(result)
                print(
                    "Later files",
                    len(receipts),
                    "unavailable",
                    receipts.count(None),
                    flush=True,
                )
                tasks = []
        receipts.extend(pool.map(retrieve, tasks))
    require(len(receipts) == 2 * len(selected), "partial selection")
    write(work / "later.json", {"selected": selected, "hashes": receipts})


if __name__ == "__main__":
    os.umask(0o077)
    root = Path(sys.argv[1])
    require(not root.resolve().is_relative_to(BASE.parent), "private only")
    if len(sys.argv) == 3:
        freeze(root, Path(sys.argv[2]))
    else:
        complete(root)
