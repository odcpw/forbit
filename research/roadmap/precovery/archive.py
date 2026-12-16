"""After forecast freeze, check for actual PS1 exposure triplets at withheld positions."""

import argparse
import importlib.util
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from collect import digest
from holdout import encode, provenance, read

spec = importlib.util.spec_from_file_location(
    "ps1", HERE.parents[1] / "round-five/motion/collect.py"
)
ps1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ps1)


def check(root, night, offline, budget, receipts):
    mjd, ra, dec = night[0]
    if not 55000 <= mjd < 58000:
        return "outside_query_window"
    cat = ps1.catalogue(root, [ra, dec], offline)
    if cat is None:
        return "metadata_unavailable"
    receipts.append(cat["sha256"])
    rows = cat["nights"].get(int(mjd), [])
    if not rows:
        return "no_qualifying_sequence"
    if budget[0] + len(rows) > 128:
        return "unexamined_budget"
    budget[0] += len(rows)
    usable = 0
    matched = False
    unavailable = 0
    for row in rows:
        info, mask = ps1.frame(root, [ra, dec], row, offline)
        receipts.append(info)
        if info["status"] == "unavailable":
            unavailable += 1
        if mask is not None and mask[64, 64]:
            usable += 1
            if abs(info["mjd_utc"] - mjd) * 86400 <= 5:
                matched = True
    if usable >= 3 and matched:
        return "central_patch_triplet"
    if unavailable:
        return "incomplete_download"
    return "failed_geometry_or_time"


def audit(root, offline):
    lock = read(HERE / "lock.json")
    truth = root / "answers.json"
    if (
        provenance() != lock["source"]
        or digest(truth.read_bytes()) != lock["inputs"][truth.name]
    ):
        raise ValueError("lock mismatch")
    budget = [0]
    receipts = []
    cases = [
        [check(root, night, offline, budget, receipts) for night in rec]
        for rec in read(truth)
    ]
    return {
        "receipts_sha256": digest(encode(receipts)),
        "frames_attempted": budget[0],
        "earlier": Counter(x[0] for x in cases),
        "third": Counter(x[1] for x in cases if len(x) == 2),
        "per_case": cases,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("private", type=Path)
    cli.add_argument("--fetch", action="store_true")
    args = cli.parse_args()
    if args.private.resolve().is_relative_to(HERE.parents[2]):
        raise ValueError("private root outside Git required")
    sys.stdout.buffer.write(encode(audit(args.private, not args.fetch)))
