"""Fresh southern pairs drawn before scoring, with historical exclusions."""

import argparse
import gzip
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
NINE = HERE.parents[1] / "round-nine"
sys.path.insert(0, str(NINE / "trial"))
import triples
from common9 import load, require, save, sha
from spoc import retrieve

START = (2, 5, 8, 27, 30, 33, 36)
LIMIT = 175


def order(work, new=False):
    triples.START = START
    triples.COUNT = 480
    return triples.choice(work, new)


def inventory(work, nine):
    eight = nine.parent / "reserve8" / "transfer"
    folder = work / "lists"
    folder.mkdir()
    for c in START:
        for s in range(c, c + 3):
            name = f"{s}.txt"
            raw = eight / "lists" / name
            data = (
                raw.read_bytes()
                if raw.exists()
                else gzip.decompress(
                    (nine / "multi/lists" / (name + ".gz")).read_bytes()
                )
            )
            (folder / name).write_bytes(data)
    rows = order(work, True)
    print(
        "Selections", len(rows), sha((work / "selection.json").read_bytes()), flush=True
    )
    hist = load(work.parent / "history.json")
    old = nine / "blind"
    require(
        sha((old / "exclude.json").read_bytes())
        == "8f83fc3d88bebb7098b33b66072ef312e4b19b841635d7f8bac7d449a45f8fbe",
        "previous exclusions",
    )
    mask = load(old / "exclude.json")
    mask["ids"] = sorted(
        set(mask["ids"])
        | set(map(int, hist["ids"]))
        | {int(row[1]) for row in load(old / "selection.json")["rows"]}
    )
    mask["positions"] += hist["previous"] + hist["current"] + hist["reserved"]
    for folder, count in ((old, 3920), (nine / "multi", 761)):
        files = list((folder / "fits").glob("*.fits"))
        require(len(files) == count, "missing history")
        for file in files:
            h = fits.getheader(file)
            mask["positions"].append([h["RA_OBJ"], h["DEC_OBJ"]])
    mask["fields"] += [p[:2] for p in load(work.parent / "motion/recent.json")["used"]]
    for entry in load(nine / "motion/selection.json")["choices"]:
        mask["fields"] += [entry["center"], *entry["positions"]]
    mask["kepler"] = sha((work / "kepler.json").read_bytes())
    save(work / "exclude.json", mask)
    print("Exclusions", sha((work / "exclude.json").read_bytes()), flush=True)


ORDER = "22bfe48c04b1bf02db1c0fb218cacf9d9cdbeec651f097a659c56ba2bbd0049f"
MASK = "e38e50f8a8c0a075ecbdc88c7a1dbd50e88ce0131085452ccd0fd061a6defde8"


def select(work, fetch=False):
    from cohort import vectors

    require(
        sha((work / "selection.json").read_bytes()) == ORDER
        and sha((work / "exclude.json").read_bytes()) == MASK,
        "different order or mask",
    )
    rows = order(work)
    m = load(work / "exclude.json")
    require(sha((work / "kepler.json").read_bytes()) == m["kepler"], "kepler history")
    prior = cKDTree(vectors(m["positions"] + load(work / "kepler.json")))
    fields = cKDTree(vectors(m["fields"]))
    reject = set(m["ids"])
    pole = np.array([0, -np.sin(np.radians(23.439)), np.cos(np.radians(23.439))])
    seen = []
    counts = dict.fromkeys(START, 0)
    audit = []
    offered = []

    def file(task):
        c, k, name = task
        path = work / "fits" / name
        if fetch:
            return retrieve((work, (c, k, name)))
        return sha(path.read_bytes()) if path.exists() else None

    (work / "fits").mkdir(exist_ok=True)
    with ThreadPoolExecutor(12) as pool:
        futures = []
        for idx in range(0, len(rows), 84):
            batch = [r for r in rows[idx : idx + 84] if counts[r[0]] < LIMIT]
            if not batch:
                break
            initial = list(pool.map(file, [(c, k, f[0]) for c, k, f in batch]))
            require(
                initial.count(None) < max(3, len(batch) // 4), "archive interrupted"
            )
            audit.extend(initial)
            for (c, k, names), h in zip(batch, initial, strict=True):
                if not h or counts[c] >= LIMIT or int(k) in reject:
                    continue
                hdr = fits.getheader(work / "fits" / names[0])
                require(hdr["TICID"] == int(k) and hdr["SECTOR"] == c, "wrong star")
                v = vectors([[hdr["RA_OBJ"], hdr["DEC_OBJ"]]])[0]
                if abs(v @ pole) <= np.sin(np.radians(55)):
                    continue
                if prior.query(v)[0] <= 2 * np.sin(np.radians(0.05)) or fields.query(v)[
                    0
                ] <= 2 * np.sin(np.radians(0.2)):
                    continue
                if seen and np.any(np.array(seen) @ v >= np.cos(np.radians(0.05))):
                    continue
                seen.append(v)
                counts[c] += 1
                offered.append([c, k, names[:2], h])
                futures.append(pool.submit(file, (c + 1, k, names[1])))
            if fetch:
                print("First files", len(audit), "eligible", counts, flush=True)
        second = [f.result() for f in futures]
    require(min(counts.values()) == LIMIT, "insufficient supply")
    return {"first": audit, "rows": offered, "second": second}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--history", type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    work = args.root / "blind"
    require(not work.resolve().is_relative_to(HERE.parents[2]), "use private storage")
    if args.history:
        inventory(work, args.history)
    else:
        doc = select(work, True)
        save(work / "archive.json", doc)
        print("Second files", len(doc["second"]), "missing", doc["second"].count(None))
