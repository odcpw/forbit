"""Fetch public KBONUS products for already spent geometric survivors only."""

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "round-three/controls"))
from audit import geometry
from inverse import download


def cohort(root):
    records = json.loads((root / "ledger.json").read_bytes())["rows"]
    cases = [
        r
        for r in records
        if r.get("locator") and geometry(r["params"]) in ("full", "partial")
    ]
    if len(cases) != 55:
        raise ValueError("unexpected frame")
    return cases


def fetch(root, case):
    k, n, h, _ = case["locator"]
    if len(h) != 64 or any(c not in "0123456789abcdef" for c in h):
        raise ValueError("invalid digest")
    dst = root / f"{h}.fits"
    if dst.is_file():
        if sha256(dst.read_bytes()).hexdigest() != h:
            raise ValueError("raw mismatch")
        return
    raw = download(k, n, h)
    if len(raw) != n or sha256(raw).hexdigest() != h:
        raise ValueError("changed input")
    with dst.open("xb") as stream:
        stream.write(raw)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with ThreadPoolExecutor(3) as pool:
        for i, _ in enumerate(
            pool.map(lambda case: fetch(root, case), cohort(root)), start=1
        ):
            print(i, flush=True)
