"""Bind the private archive and construct a shared, absolute-time, three-visit sample."""

import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cohort import choice, select
from triples import START

# isort: split
from spoc import load, require, sha, write

D = 1560 / 86400


def exposure(path, c, tic, expected):
    data = path.read_bytes()
    require(sha(data) == expected, "product drift")
    with fits.open(path, memmap=False) as doc:
        h, e = doc[0].header, doc[1].header
        require(
            h["TELESCOP"] == "TESS"
            and h["SECTOR"] == c
            and h["TICID"] == e["TICID"] == int(tic)
            and e["EXTNAME"] == "LIGHTCURVE"
            and e["TIMESYS"] == "TDB"
            and e["BJDREFI"] == 2457000
            and e["BJDREFF"] == 0
            and abs(e["TIMEDEL"] * 86400 - 120) < 1.0e-4,
            "identity or time origin",
        )
        end = 0
        for hdu in doc:
            meta = hdu.fileinfo()
            require(
                "CHECKSUM" in hdu.header and meta["hdrLoc"] == end, "missing checksum"
            )
            start = end
            end = meta["datLoc"] + meta["datSpan"]
            checksum = int(
                np.frombuffer(data[start:end], dtype=">u4").sum(dtype=np.uint64)
            )
            while checksum > 0xFFFFFFFF:
                checksum = (checksum & 0xFFFFFFFF) + (checksum >> 32)
            require(checksum == 0xFFFFFFFF, "HDU mismatch")
        require(end == len(data), "incomplete FITS")
        a = doc[1].data
        t = a["TIME"].astype(float)
        y = a["PDCSAP_FLUX"].astype(float)
        ids = a["CADENCENO"].astype(int)
        require(np.all(np.diff(ids) > 0), "cadence order")
        good = (a["QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
        first = np.flatnonzero((ids - ids[0]) % 13 == 0)
        bins = first[first <= len(t) - 13, None] + np.arange(13)
        keep = good[bins].all(1) & (np.diff(ids[bins], axis=1) == 1).all(1)
        keep &= (abs(np.diff(t[bins], axis=1) * 86400 - 120) < 1).all(1)
        use = bins[keep]
        if len(use) < 600:
            return None
        x = t[use].mean(1)
        f = y[use].mean(1)
        if np.ptp(x) < 16 or np.min(np.diff(x)) < 0.99 * D:
            return None
        return x, f / np.median(f) - 1


def archive(work):
    require(
        sha((work / "selection.json").read_bytes())
        == "856b9eeb48ba256eca611b365bc5ab1fa876d37ac0c2ff21291d1bcb1666c45e"
        and sha((work / "exclude.json").read_bytes())
        == "8f83fc3d88bebb7098b33b66072ef312e4b19b841635d7f8bac7d449a45f8fbe",
        "different order or exclusion mask",
    )
    pool = choice(work)
    doc = load(work / "later.json")
    selected = doc["selected"]
    fresh = [[c, k, files] for c, k, files in select(work, pool)]
    require(
        fresh == selected and 2 * len(selected) == len(doc["hashes"]),
        "inconsistent order",
    )
    paths = [work / "fits" / names[0] for _, _, names in pool]
    first = [sha(p.read_bytes()) if p.exists() else None for p in paths]
    return {
        "first": first,
        "selection": sha((work / "selection.json").read_bytes()),
        "exclude": sha((work / "exclude.json").read_bytes()),
        "later": sha((work / "later.json").read_bytes()),
    }


def prepare(work, outputs=None):
    inventory = archive(work)
    hashes = {
        k: h for (_, k, _), h in zip(choice(work), inventory["first"], strict=True)
    }
    doc = load(work / "later.json")
    rows = []
    seen = set()
    counts, held = Counter(), Counter()
    for idx, (c, k, files) in enumerate(doc["selected"]):
        checks = [hashes[k], *doc["hashes"][2 * idx : 2 * idx + 2]]
        if None in checks:
            held["missing"] += 1
            continue
        segments = [
            exposure(work / "fits" / name, c + i, k, check)
            for i, (name, check) in enumerate(zip(files, checks, strict=True))
        ]
        if any(s is None for s in segments):
            held["sampling"] += 1
            continue
        t, y = map(np.concatenate, zip(*segments, strict=True))
        t = t - t[0]
        require(np.all(np.diff(t) > 0.99 * D), "overlap")
        if counts[c] >= 150:
            held["surplus"] += 1
            continue
        counts[c] += 1
        key = sha(y.tobytes())
        require(key not in seen, "duplicate data")
        seen.add(key)
        rows.append((c, k, checks, t, y, len(t) - len(segments[-1][0])))
        if len(rows) % 150 == 0:
            print("Admitted", len(rows), flush=True)
    print("Admission", dict(counts), dict(held), flush=True)
    require(
        counts == dict.fromkeys(START, 150) and len({r[1] for r in rows}) == 1050,
        "insufficient eligible hosts",
    )
    if outputs:
        outputs.mkdir()
        files = []
        for idx, (c, _, _, t, y, split) in enumerate(rows):
            path = outputs / f"{idx:04d}.npz"
            np.savez(path, t=t, y=y, split=split, c=c)
            files.append(sha(path.read_bytes()))
        write(outputs / "files.json", files)
        write(outputs / "inventory.json", inventory)
    return rows, {"entered": {str(c): n for c, n in counts.items()}, "held": dict(held)}


if __name__ == "__main__":
    os.umask(0o077)
    prepare(Path(sys.argv[1]), Path(sys.argv[2]))
