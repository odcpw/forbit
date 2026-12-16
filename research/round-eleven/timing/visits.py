"""Build an identity-only TESS cohort and collect two search sectors before a third."""

import argparse
import csv
import gzip
import os
import re
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path[:0] = [str(BASE / "round-nine/trial"), str(BASE / "round-ten/seasons")]
from cohort import vectors
from ledger import private
from spoc import load, require, retrieve, sha, write


def inputs(work):
    """Only catalogue membership enters. Do not extract any period, epoch or depth."""
    root = work.parents[1]
    ten = root / "reserve10"
    old = ten / "blind"
    hist = load(work.parent / "history.json")
    mask = load(old / "exclude.json")
    ids = (
        set(mask["ids"])
        | set(map(int, hist["ids"]))
        | {int(r[1]) for r in load(old / "selection.json")["rows"]}
    )
    require(sha((old / "kepler.json").read_bytes()) == mask["kepler"], "mask")
    sky = mask["positions"] + load(old / "kepler.json")
    sky.extend(hist["previous"] + hist["current"] + hist["reserved"])
    # First-sector pointing plus any later pointing recorded by the trial.
    for path in sorted((old / "fits").glob("*.fits")):
        h = fits.getheader(path)
        sky.append([h["RA_OBJ"], h["DEC_OBJ"]])
    fields = mask["fields"]
    for folder in (ten, work.parent):
        fields.extend(p[:2] for p in load(folder / "motion/recent.json")["used"])
    for spec in ("selection", "wide-selection"):
        for v in load(ten / f"motion/{spec}.json")["choices"]:
            fields.extend([v["center"], *v["positions"]])
    source = {}
    for name in ("eb", "toi"):
        path = ten / "catalogs" / f"{name}.csv"
        source[name] = sha(path.read_bytes())
    with (ten / "catalogs/eb.csv").open() as f:
        group = {int(r["tess_id"]): "EB" for r in csv.DictReader(f)}
    with (ten / "catalogs/toi.csv").open() as f:
        for r in csv.DictReader(f):
            k = int(r["tid"])
            if r["tfopwg_disp"] in ("KP", "CP"):
                group[k] = "KP_CP"
            elif r["tfopwg_disp"] == "PC" and group.get(k) != "KP_CP":
                group[k] = "PC"
    candidates = defaultdict(dict)
    for s in range(1, 97):
        paths = [
            root / "reserve8/transfer/lists" / f"{s}.txt",
            root / "reserve9/blind/lists" / f"{s}.txt",
            root / "reserve9/multi/lists" / f"{s}.txt.gz",
        ]
        path = next((p for p in paths if p.exists()), None)
        if not path:
            continue
        data = path.read_bytes()
        if path.suffix == ".gz":
            data = gzip.decompress(data)
        source[s] = sha(data)
        pattern = (
            rf"^curl -C - -L -o (tess\d{{13}}-s{s:04d}-(\d{{16}})-\d{{4}}-s_lc\.fits) "
        )
        matches = re.findall(pattern, data.decode(), re.MULTILINE)
        require(len(matches) > 10000, "incomplete list")
        for name, key in matches:
            if int(key) in group and int(key) not in ids:
                require(s not in candidates[key], "duplicate listing")
                candidates[key][s] = name
    counts = Counter()
    pool = []
    for k in sorted(candidates, key=lambda k: sha(f"real-timing-11/{k}".encode())):
        g = group[int(k)]
        by_sector = candidates[k]
        starts = [
            s for s in sorted(by_sector) if s + 1 in by_sector and s + 2 in by_sector
        ]
        if starts and counts[g] < 72:
            c = starts[0]
            pool.append([g, c, k, [by_sector[c + i] for i in range(3)]])
            counts[g] += 1
    return {
        "inputs": {str(k): v for k, v in source.items()},
        "pool": pool,
        "sky": sky,
        "fields": fields,
    }


def download(work, pool, index):
    (work / "fits").mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as workers:
        rows = list(
            workers.map(
                retrieve,
                ((work, (s + index, k, names[index])) for _, s, k, names in pool),
            )
        )
    require(
        rows and rows.count(None) <= 0.05 * len(rows), "check archive before closing"
    )
    print("Products", index + 1, len(rows), "missing", rows.count(None), flush=True)
    return rows


def select(work):
    doc = inputs(work)
    pool = doc["pool"]
    write(work / "pool.json", doc)
    require(
        all(not (work / "fits" / r[3][2]).exists() for r in pool), "previous holdout"
    )
    prior = cKDTree(vectors(doc["sky"]))
    fields = cKDTree(vectors(doc["fields"]))
    first = download(work, pool, 0)
    seen, chosen = [], []
    exclusions = Counter()
    for row, h in zip(pool, first, strict=True):
        if h is None:
            exclusions["missing"] += 1
            continue
        _, c, k, names = row
        hdr = fits.getheader(work / "fits" / names[0])
        require(hdr["TICID"] == int(k) and hdr["SECTOR"] == c, "identity")
        v = vectors([[hdr["RA_OBJ"], hdr["DEC_OBJ"]]])[0]
        if prior.query(v)[0] <= 2 * np.sin(np.radians(0.05)) or fields.query(v)[
            0
        ] <= 2 * np.sin(np.radians(0.2)):
            exclusions["previous"] += 1
        elif seen and np.any(np.array(seen) @ v >= np.cos(np.radians(0.05))):
            exclusions["neighbor"] += 1
        else:
            seen.append(v)
            chosen.append(row)
    second = download(work, chosen, 1)
    data = {
        "pool": sha((work / "pool.json").read_bytes()),
        "first": first,
        "chosen": chosen,
        "second": second,
        "excluded": dict(exclusions),
    }
    write(work / "roster.json", data)
    print("Selected", Counter(r[0] for r in chosen), "excluded", exclusions)


def roster(work):
    doc = load(work / "roster.json")
    require(sha((work / "pool.json").read_bytes()) == doc["pool"], "pool changed")
    pool = load(work / "pool.json")["pool"]
    first = {r[2]: h for r, h in zip(pool, doc["first"], strict=True)}
    return [
        (r, first[r[2]], h) for r, h in zip(doc["chosen"], doc["second"], strict=True)
    ]


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    work = parser.parse_args().work.resolve()
    private(work)
    select(work)
