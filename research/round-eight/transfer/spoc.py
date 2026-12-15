"""Select blinded TESS light-curve names and acquire only those from the public archive."""

import argparse
import hashlib
import http.client
import json
import os
import re
import secrets
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

SECTORS = (1, 2, 5, 7, 9, 11, 13)
N = 188
INDEX = "https://archive.stsci.edu/missions/tess/download_scripts/sector/"
AWS = "stpubdata.s3.amazonaws.com"
local = threading.local()


def require(test, message):
    if not test:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def write(path, value):
    with path.open("x") as f:
        json.dump(value, f, sort_keys=True, allow_nan=False, indent=1)
        f.write("\n")


def targets(root):
    path = root / "salt"
    salt = path.read_text().strip()
    require(re.fullmatch("[0-9a-f]{64}", salt), "invalid salt")
    hashes, roster = {}, []
    for s in SECTORS:
        raw = (root / "lists" / f"{s}.txt").read_bytes()
        hashes[str(s)] = sha(raw)
        offered = {}
        lines = raw.decode().splitlines()
        require(lines[0] == "#!/bin/sh", "wrong listing")
        for line in lines[1:]:
            if line.startswith("#") or not line.strip():
                continue
            m = re.fullmatch(
                rf"curl -C - -L -o (tess[0-9]{{13}}-s{s:04d}-([0-9]{{16}})-[0-9]{{4}}-s_lc\.fits) https://mast\.stsci\.edu/api/v0.1/Download/file/\?uri=mast:TESS/product/\1",
                line.strip(),
            )
            require(m and m[2] not in offered, "duplicate or unknown light curve")
            offered[m[2]] = m[1]
        require(len(offered) > 15000, "incomplete target pool")
        keys = sorted(offered, key=lambda k: sha(f"{salt}/{s}/{k}".encode()))
        roster.extend([[s, k, offered[k]] for k in keys[:N]])
    return {"salt": sha(salt.encode()), "lists": hashes, "rows": roster}


def select(root):
    (root / "lists").mkdir(exist_ok=True)
    for s in SECTORS:
        path = root / "lists" / f"{s}.txt"
        if not path.exists():
            with urlopen(INDEX + f"tesscurl_sector_{s}_lc.sh", timeout=60) as r:
                raw = r.read(6000001)
                require(
                    len(raw) == int(r.headers["Content-Length"]) <= 6000000,
                    "short list",
                )
            path.write_bytes(raw)
    if not (root / "salt").exists():
        (root / "salt").write_text(secrets.token_hex(32))
    selection = targets(root)
    path = root / "selection.json"
    if not path.exists():
        write(path, selection)
    require(load(path) == selection, "changed order")
    print(
        "Frozen selections", len(selection["rows"]), sha(path.read_bytes()), flush=True
    )
    return selection["rows"]


def retrieve(args):
    root, (s, key, name) = args
    path = root / "fits" / name
    if path.exists():
        return sha(path.read_bytes())
    part = "/".join(key[i : i + 4] for i in range(0, 16, 4))
    for _ in range(3):
        if getattr(local, "conn", None) is None:
            local.conn = http.client.HTTPSConnection(AWS, timeout=45)
        try:
            local.conn.request("GET", f"/tess/public/tid/s{s:04d}/{part}/{name}")
            r = local.conn.getresponse()
            b = r.read(2500001)
            require(
                r.status == 200
                and len(b) == int(r.headers["Content-Length"]) <= 2500000
                and b.startswith(b"SIMPLE  =")
                and len(b) % 2880 == 0,
                "bad response",
            )
            tmp = path.with_suffix(".partial")
            tmp.write_bytes(b)
            tmp.replace(path)
            return sha(b)
        except (OSError, http.client.HTTPException, ValueError):
            local.conn.close()
            local.conn = None
    return None


def fetch(root, rows):
    (root / "fits").mkdir(exist_ok=True)
    require(not (root / "receipts.json").exists(), "closed")
    results = []
    with ThreadPoolExecutor(6) as pool:
        for value in pool.map(retrieve, ((root, r) for r in rows)):
            results.append(value)
            if len(results) % 100 == 0:
                print(
                    len(results),
                    "processed,",
                    results.count(None),
                    "unavailable",
                    flush=True,
                )
    write(
        root / "receipts.json",
        {"files": results, "selection": sha((root / "selection.json").read_bytes())},
    )
    print("Retrieved", len(rows) - results.count(None), "of", len(rows))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("work", type=Path)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    os.umask(0o077)
    require(
        not args.work.resolve().is_relative_to(Path(__file__).resolve().parents[3]),
        "private directory only",
    )
    rows = select(args.work)
    if args.fetch:
        fetch(args.work, rows)
