"""Get a private replay packet from the prior Gaia double-line crossmatch."""

import hashlib
import itertools
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import duckdb

INPUTS = {
    "audit.json": "bf0d87efbec7ec6e74d73e73507dff5a044bf54b1f76181ef9a432290c034675",
    "record.json": "1d7ab9ec6b01cb69e975df32a974f89277ab13612919b9d44811518f5ab4e05d",
}


def read(p, sha):
    raw = p.read_bytes()
    if hashlib.sha256(raw).hexdigest() != sha:
        raise ValueError("Archive digest mismatch")
    return raw


def extract(root):
    audit, record = [json.loads(read(root / f, h)) for f, h in INPUTS.items()]
    excluded = {k for ids in record["esa_advisories_kic"].values() for k in ids}
    disputed = {r["kic"] for r in record["disagreements"]}
    all_hosts = audit["targets"]
    usage = Counter(int(m["source_id"]) for r in all_hosts for m in r["matches"])
    if len({r["kic"] for r in all_hosts}) != len(all_hosts) or len(all_hosts) != 437:
        raise ValueError("Host list changed")
    links = []
    counters = Counter()
    for host in all_hosts:
        matches = host["matches"]
        for m in matches:
            labs = {e["table"] for e in m["evidence"]}
            if "double" not in labs:
                continue
            key = int(m["source_id"])
            counters["matched_counterparts"] += 1
            if len(matches) != 1 or m["separation"] > 1 or usage[key] != 1:
                counters["association"] += 1
            elif m["pmra"] is None or m["pmdec"] is None:
                counters["missing_motion"] += 1
            elif labs.intersection({"pair", "pair_supp", "chance"}):
                counters["pair_flag"] += 1
            elif host["kic"] in excluded:
                counters["orbit_advisory"] += 1
            else:
                valid = next(
                    r["valid"] for r in m["evidence"] if r["table"] == "double"
                )
                links.append((key, host, valid))
    files = []
    for name, h in audit["sha256"].items():
        if name.startswith("RvsEpochParametersDouble_") and name.endswith(".parquet"):
            f = root / "Spectroscopy" / "RvsEpochParametersDouble" / name
            read(f, h)
            files.append(str(f))
    visits = defaultdict(list)
    with duckdb.connect() as db:
        db.read_parquet(files, hive_partitioning=False).create_view("lines")
        items = db.execute(
            """SELECT source_id,transit_id,obs_time_rv,radial_velocity_primary,
         radial_velocity_secondary FROM lines WHERE rv_validity_flag_primary
         AND rv_validity_flag_secondary AND source_id=ANY(?) ORDER BY obs_time_rv,transit_id""",
            [[s for s, _, _ in links]],
        ).fetchall()
    if len({r[1] for r in items}) != len(items):
        raise ValueError("Duplicate transit IDs")
    for sid, _, t, v1, v2 in items:
        if not all(map(math.isfinite, (t, v1, v2))):
            raise ValueError("Invalid measurement marked usable")
        visits[sid].append((t, v1, v2))
    inputs = []
    labels = []
    for sid, host, valid in links:
        rows = visits[sid]
        if len(rows) != valid:
            raise ValueError("Wrong valid count")
        if (
            len(rows) < 9
            or 1 + sum(b[0] - a[0] > 0.75 for a, b in itertools.pairwise(rows)) < 9
        ):
            counters["coverage"] += 1
            continue
        # No IDs in the packet. The split separates period comparison from velocity fitting.
        inputs.append([[t - rows[0][0], v1, v2] for t, v1, v2 in rows])
        labels.append([host["period"], host["kic"] in disputed])
    counters["eligible"] = len(inputs)
    return {
        "visits": inputs,
        "counts": dict(counters),
        "hosts": len(all_hosts),
        "disagreements": len(disputed),
        "files": len(files),
    }, labels


if __name__ == "__main__":
    folder, out = map(Path, sys.argv[1:])
    out.mkdir(exist_ok=True)
    for key, value in zip(("lines", "periods"), extract(folder), strict=True):
        (out / (key + ".json")).write_text(json.dumps(value, sort_keys=True) + "\n")
