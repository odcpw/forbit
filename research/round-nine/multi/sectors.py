"""Additional observations for the southern round-eight TESS sample."""

import argparse
import gzip
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
EIGHT = HERE.parents[1] / "round-eight/transfer"
sys.path.insert(0, str(EIGHT))
from experiment import admit, digest, load, require, sha, verify
from spoc import INDEX, SECTORS, fetch, write

LOOK = (*range(2, 14), *range(27, 40), *range(61, 70), *range(87, 97))


def roster(old):
    verify()
    rows, admission = admit(old)
    lock = load(EIGHT / "lock.json")
    require(
        admission == lock["admission"]
        and digest([[s, k, h] for s, k, h, _, _ in rows]) == lock["roster"],
        "wrong parent study",
    )
    return rows


def listing(old, root, s, download):
    if s in SECTORS:
        data = (old / "lists" / f"{s}.txt").read_bytes()
    else:
        path = root / "lists" / f"{s}.txt.gz"
        if path.exists():
            data = gzip.decompress(path.read_bytes())
        else:
            require(download, "missing sector listing")
            with urlopen(INDEX + f"tesscurl_sector_{s}_lc.sh", timeout=60) as r:
                data = r.read(8_000_001)
                require(
                    len(data) == int(r.headers["Content-Length"]) <= 8_000_000,
                    "wrong length",
                )
            with path.open("xb") as f:
                f.write(gzip.compress(data, mtime=0))
    names = {}
    for line in data.decode().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        m = re.fullmatch(
            rf"curl -C - -L -o (tess[0-9]{{13}}-s{s:04d}-([0-9]{{16}})-[0-9]{{4}}-s_lc\.fits) https://mast\.stsci\.edu/api/v0\.1/Download/file/\?uri=mast:TESS/product/\1",
            line.strip(),
        )
        require(m and m[2] not in names, f"bad listing {s}")
        names[m[2]] = m[1]
    require(len(names) > 5000, f"short listing {s}")
    return sha(data), names


def select(old, root, rows, download=False):
    with ThreadPoolExecutor(3) as pool:
        indices = dict(
            zip(
                LOOK,
                pool.map(lambda s: listing(old, root, s, download), LOOK),
                strict=True,
            )
        )
    offers = []
    for run, k, _, _, _ in rows:
        for s, (receipt, names) in indices.items():
            if s > int(run[1:]) and k in names:
                offers.append([s, k, names[k]])
                break
    offers.sort(key=lambda x: sha(f"first-later-sector/{x[1]}".encode()))
    decisions = {
        "hashes": {str(s): h for s, (h, _) in indices.items()},
        "offers": len(offers),
        "rows": offers[:850],
    }
    path = root / "selection.json"
    if download and not path.exists():
        write(path, decisions)
    require(load(path) == decisions, "changed selection")
    print("Offers and attempts", len(offers), len(decisions["rows"]), flush=True)
    return decisions["rows"]


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("old", type=Path)
    p.add_argument("root", type=Path)
    args = p.parse_args()
    require(
        not args.root.resolve().is_relative_to(HERE.parents[2]),
        "private directory required",
    )
    (args.root / "lists").mkdir(parents=True, exist_ok=True)
    options = select(args.old, args.root, roster(args.old), True)
    fetch(args.root, options)
