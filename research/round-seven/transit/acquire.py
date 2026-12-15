"""Frozen K2 target lists and public MAST long-cadence products. No flux selections."""

import argparse
import fcntl
import hashlib
import http.client
import json
import os
import secrets
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
CAMPAIGNS = {1: 32, 4: 33, 5: 31, 6: 35, 8: 38, 12: 39, 15: 22}
COUNT = 220
CATALOG = "https://archive.stsci.edu/missions/k2/catalogs/cdpp_values/"
AWS = "stpubdata.s3.amazonaws.com"
local = threading.local()


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def save(path, doc):
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(doc, sort_keys=True, allow_nan=False, indent=1) + "\n")
    tmp.replace(path)


def select(root, offline):
    folder = root / "lists"
    saved = root / "selection.json"
    require(not offline or saved.is_file(), "no selection")
    salt = load(saved)["salt"] if saved.exists() else secrets.token_hex(32)
    pools = {}
    hashes = {}
    for c, dr in CAMPAIGNS.items():
        f = folder / f"{c}.txt"
        if not offline and not f.exists():
            with urlopen(
                CATALOG + f"C{c:02d}-DRN{dr}-CDPP-Values.txt", timeout=90
            ) as res:
                raw = res.read(12000001)
                require(
                    len(raw) <= 12000000
                    and len(raw) == int(res.headers.get("Content-Length", 0)),
                    "short list",
                )
            f.write_bytes(raw)
        raw = f.read_bytes()
        require(
            f"Campaign {c:02d}, Data Release {dr}".encode() in raw[:200],
            "wrong K2 release",
        )
        hashes[str(c)] = sha(raw)
        names = [
            s.partition(",")[0].strip()
            for s in raw.decode().splitlines()
            if s.strip() and not s.startswith("#")
        ]
        require(
            len(names) > 10000
            and len(set(names)) == len(names)
            and all(v.isdecimal() and len(v) == 9 for v in names),
            "target list",
        )
        pools[c] = sorted(names, key=lambda k: sha(f"{salt}/{c}/{k}".encode()))[:COUNT]
    result = {
        "salt": salt,
        "sha": hashes,
        "rows": [[c, pools[c][i]] for i in range(COUNT) for c in CAMPAIGNS],
    }
    if saved.exists():
        require(load(saved) == result, "roster changed")
    else:
        save(saved, result)
    return result["rows"]


def name(c, k):
    return f"ktwo{k}-c{c:02d}_llc.fits"


def pull(root, pair):
    c, k = pair
    filename = name(c, k)
    path = root / "fits" / filename
    url = f"/k2/public/lightcurves/c{c}/{k[:4]}00000/{k[4:6]}000/{filename}"
    if path.exists():
        body = path.read_bytes()
    else:
        error = "unavailable"
        for attempt in range(3):
            time.sleep((0.18, 1.5, 5)[attempt])
            try:
                if getattr(local, "conn", None) is None:
                    local.conn = http.client.HTTPSConnection(AWS, timeout=25)
                local.conn.request(
                    "GET", url, headers={"User-Agent": "fOrbit observation reserve/7"}
                )
                response = local.conn.getresponse()
                body = response.read(2000001)
                if response.status in (403, 404, 429, 503):
                    return {"error": response.status}
                require(
                    response.status == 200
                    and 0 < len(body) <= 2000000
                    and len(body) == int(response.getheader("Content-Length", 0)),
                    "transmission",
                )
                require(
                    body.startswith(b"SIMPLE  ") and len(body) % 2880 == 0,
                    "invalid FITS",
                )
                tmp = path.with_suffix(".part")
                tmp.write_bytes(body)
                tmp.replace(path)
                break
            except (OSError, ValueError, http.client.HTTPException) as exc:
                error = type(exc).__name__
                if getattr(local, "conn", None):
                    local.conn.close()
                local.conn = None
        else:
            return {"error": error}
    return {"bytes": len(body), "sha": sha(body)}


def collect(root):
    os.umask(0o077)
    require(
        not root.resolve().is_relative_to(HERE.parents[2]), "private storage required"
    )
    for subdir in ("lists", "fits"):
        (root / subdir).mkdir(parents=True, exist_ok=True)
    with (root / ".lock").open("a") as fd:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        rows = select(root, False)
        ledger = root / "receipts.json"
        require(not ledger.exists(), "already collected")
        out = []
        with ThreadPoolExecutor(6) as pool:
            for i in range(0, len(rows), 35):
                chunk = list(pool.map(lambda r: pull(root, r), rows[i : i + 35]))
                out.extend(chunk)
                print(
                    "Attempts",
                    len(out),
                    "misses",
                    sum("error" in x for x in out),
                    flush=True,
                )
                require(
                    not any(x.get("error") in (429, 503) for x in chunk), "archive busy"
                )
                require(
                    sum("error" in x for x in chunk) < 20, "check archive availability"
                )
        save(
            ledger,
            {"selection": sha((root / "selection.json").read_bytes()), "rows": out},
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    collect(parser.parse_args().root)
