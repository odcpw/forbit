"""Rebuild the selected recurring controls and collect their TESS target pixels."""

import csv
import hashlib
import json
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
TEN = HERE.parents[1] / "round-ten" / "trial"
sys.path.insert(0, str(TEN))
import continuation as prior
from continuation import load, require, sha

TABLES = [
    (
        "ps",
        "tic_id",
        "pl_orbper",
        "8fc3c67fc21d0aec383f06dd99bff5415df651d647e285d76e62e6cd8b31899d",
    ),
    (
        "toi",
        "tid",
        "pl_orbper",
        "17aaaff8a9bff02c0cb27b0e7e99aeb5ad35804577d9ca27bfa42e70f79bea71",
    ),
    (
        "eb",
        "tess_id",
        "period",
        "97e81f6c01716a431379ab6bd37d1182b611a485107110e0eba830f817ba7a8f",
    ),
    (
        "live-clean",
        "tic__tess_id",
        "period",
        "bf5d8bb71ba83136d2b3b449cdb01412667c7bfca5e9c3d4e10807be77413e68",
    ),
]


def write(path, data):
    blob = json.dumps(data, sort_keys=True, indent=1, allow_nan=False) + "\n"
    if path.exists():
        require(blob == path.read_text(), "existing record differs")
    else:
        with path.open("x") as f:
            f.write(blob)


def enroll(old, root):
    """Verify the private handoff against the published predictions and archived flux."""
    handoff = load(old / "continuations-private.json")
    predictions = load(old / "anonymous/predictions.json")
    lock = load(TEN / "lock.json")
    require(
        prior.seal(lock, predictions) == load(TEN / "seal.json"), "different search"
    )
    names = {int(k): ns for _, k, ns in prior.order(old / "blind")}
    lookup = {}
    for line in (TEN / "decisions.jsonl").read_text().splitlines():
        (_, _, truth, tags), _ = json.loads(line)
        pair, keep, _ = predictions[tags[1]]
        if keep:
            [clock] = [q for q in pair if abs(q[0] / truth[0][0] - 1) > 0.001]
            lookup[tags[1]] = clock
    receipts = load(old / "continuation/hashes.json")
    require(
        prior.digest(receipts) == load(TEN / "continuation.json")["receipts"]
        and len(lookup) == len(handoff) == 23,
        "wrong handoff",
    )
    late = {h: tag for tag, h in receipts.items()}
    used = set()
    selected = []
    for k, v in handoff.items():
        ns = names[int(k)]
        paths = [
            old / ("blind" if i < 2 else "continuation") / "fits" / n
            for i, n in enumerate(ns)
        ]
        hashes = [sha(p.read_bytes()) for p in paths]
        tag = late[hashes[2]]
        clock = lookup[tag]
        require(clock == v["clock"] and tag not in used, "wrong clock")
        used.add(tag)
        a, b, c = [
            prior.exposure(p, v["s"] + i, k, h)
            for i, (p, h) in enumerate(zip(paths, hashes, strict=True))
        ]
        t0 = a[0][0]
        flags = prior.check(
            np.r_[a[0], b[0]] - t0, np.r_[a[1], b[1]], c[0] - t0, c[1], clock
        )
        require(flags == v["flags"], "recurrence changed")
        if not flags["recurring"]:
            continue
        h = fits.getheader(paths[2])
        selected.append(
            {
                "tic": int(k),
                "sector": v["s"],
                "ra": h["RA_OBJ"],
                "dec": h["DEC_OBJ"],
                "tmag": h["TESSMAG"],
                "names": [n.replace("_lc.", "_tp.") for n in ns],
                "clock": [clock[0], clock[1] + t0, clock[2]],
                "matches": [],
            }
        )
    for name, col, pcol, digest in TABLES:
        path = old / "catalogs" / (name + ".csv")
        require(sha(path.read_bytes()) == digest, "different catalog")
        index = {r["tic"]: r for r in selected}
        for row in csv.DictReader(path.open()):
            k = row[col].replace("TIC ", "").strip()
            if k.isdigit() and int(k) in index:
                r = index[int(k)]
                q = float(row[pcol] or "nan")
                if (
                    math.isfinite(q)
                    and q > 0
                    and any(
                        abs(r["clock"][0] / (q * m) - 1) <= 0.001 for m in (0.5, 1, 2)
                    )
                ):
                    r["matches"].append(name)
    selected = [r for r in selected if not r["matches"] or "ps" in r["matches"]]
    for i, r in enumerate(sorted(selected, key=lambda r: bool(r["matches"]))):
        r["code"] = "K" if r["matches"] else f"S{i + 1:02d}"
    require(
        len(used) == 23
        and sum(not r["matches"] for r in selected) == 10
        and len(selected) == 11,
        "selection",
    )
    write(root / "targets.json", sorted(selected, key=lambda r: r["code"]))


def filehash(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def checkfile(path, r, s):
    with fits.open(path, memmap=True) as f:
        h = f[1].header
        require(
            f[0].header["TELESCOP"] == "TESS"
            and f[0].header["TICID"] == r["tic"]
            and f[0].header["SECTOR"] == s
            and h["EXTNAME"] == "PIXELS"
            and h["TIMESYS"] == "TDB"
            and h["BJDREFI"] == 2457000
            and h["BJDREFF"] == 0
            and abs(h["TIMEDEL"] * 86400 - 120) < 1e-4
            and f[2].name == "APERTURE",
            "wrong pixels",
        )
        data = np.memmap(path, dtype=">u4", mode="r")
        end = 0
        for i, hdu in enumerate(f):
            m = hdu.fileinfo()
            require(end == m["hdrLoc"], "missing HDU")
            end = m["datLoc"] + m["datSpan"]
            if i >= 3 and "CHECKSUM" not in hdu.header:
                continue
            total = int(data[m["hdrLoc"] // 4 : end // 4].sum(dtype=np.uint64))
            while total > 0xFFFFFFFF:
                total = (total & 0xFFFFFFFF) + (total >> 32)
            require(total == 0xFFFFFFFF and "CHECKSUM" in hdu.header, "HDU checksum")
        require(end == path.stat().st_size, "length")


def fetch(job):
    root, r, i = job
    name = r["names"][i]
    path = root / "pixels" / name
    s = r["sector"] + i
    if not path.exists():
        token = f"{r['tic']:016d}"
        prefix = "/".join(token[j : j + 4] for j in range(0, 16, 4))
        urls = [
            f"https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/{name}",
            f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04d}/{prefix}/{name}",
        ]
        for url in urls * 2:
            try:
                tmp = path.with_suffix(".partial")
                with urlopen(url, timeout=95) as response, tmp.open("wb") as f:
                    while block := response.read(1 << 20):
                        f.write(block)
                        require(f.tell() < 500_000_000, "size limit")
                checkfile(tmp, r, s)
                tmp.replace(path)
                break
            except (OSError, ValueError, EOFError) as exc:
                print(r["code"], s, type(exc).__name__, str(exc)[:90], flush=True)
                time.sleep(2)
    checkfile(path, r, s)
    print(r["code"], s, path.stat().st_size, flush=True)
    return name, filehash(path)


if __name__ == "__main__":
    old, root = map(Path, sys.argv[1:])
    require(not root.resolve().is_relative_to(HERE.parents[2]), "private root only")
    (root / "pixels").mkdir(exist_ok=True, parents=True)
    enroll(old, root)
    jobs = [(root, r, i) for i in [2, 0, 1] for r in load(root / "targets.json")]
    with ThreadPoolExecutor(3) as pool:
        write(root / "pixels.json", dict(pool.map(fetch, jobs)))
