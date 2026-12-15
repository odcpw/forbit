"""Extend only the unscored round-five background selection. No detections here."""

import argparse
import fcntl
import hashlib
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
FIVE = BASE / "round-five"
sys.path[:0] = [str(HERE), str(FIVE / "transit"), str(BASE / "round-three/blind")]
import collect
from design import LIMIT, RUNS, require


def load(path):
    return json.loads(path.read_bytes())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lock(work):
    os.umask(0o077)
    require(not work.resolve().is_relative_to(BASE.parent), "private path required")
    work.mkdir(parents=True, exist_ok=True)
    fd = (work / ".lock").open("a")
    fcntl.flock(fd, fcntl.LOCK_NB | fcntl.LOCK_EX)
    return fd


def record(path, value, check=False):
    if path.exists():
        require(load(path) == value, "frozen record changed")
    else:
        require(not check, "no frozen record")
        collect.save(path, value)


def extend(prior, work, check):
    old = prior / "transit"
    summary = load(FIVE / "summary.json")
    require(
        sha(old / "inventory.json")
        == summary["ledger_sha256"]["transit/inventory.json"],
        "changed original inventory",
    )
    original = load(old / "selection.json")
    require(
        sha(old / "selection.json") == load(old / "inventory.json")["roster_sha256"],
        "changed selection",
    )
    require(collect.RUNS == RUNS, "unexpected observing runs")
    previous = collect.PER_RUN
    try:
        collect.PER_RUN = LIMIT
        plan = collect.select(old, original["salt"], True)
    finally:
        collect.PER_RUN = previous
    cut = len(original["rows"])
    require(
        plan["sources"] == original["sources"]
        and plan["rows"][:cut] == original["rows"],
        "changed prefix",
    )
    record(work / "selection.json", plan, check)
    directory = work / "fits"
    path = work / "receipts.json"
    if not path.exists():
        require(not check, "missing receipts")
        directory.mkdir(exist_ok=True)
        receipts = []
        with ThreadPoolExecutor(4) as pool:
            rows = plan["rows"][cut:]
            for i in range(0, len(rows), 20):
                batch = list(
                    pool.map(lambda r: collect.acquire(work, r), rows[i : i + 20])
                )
                receipts.extend(batch)
                require(
                    not any(r.get("error") in (429, 503) for r in batch),
                    "archive throttled",
                )
                print("New transfers attempted", len(receipts), flush=True)
        record(path, receipts)
    fresh = load(path)
    rows = []
    for original_row, receipt in zip(plan["rows"][cut:], fresh, strict=True):
        require(
            all(receipt[k] == v for k, v in original_row.items()),
            "transfer order changed",
        )
        rows.append(collect.coverage(work, receipt))
    result = {
        "rows": rows,
        "selection": sha(work / "selection.json"),
        "receipts": sha(path),
    }
    record(work / "inventory.json", result, check)
    print(
        "Additional usable backgrounds",
        sum(r["status"] == "eligible" for r in rows),
        flush=True,
    )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("prior", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    with lock(a.work):
        extend(a.prior, a.work, a.check)
