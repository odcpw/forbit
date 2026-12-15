"""Recompute enrollment and all cross-study exclusions from the private archives."""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from design import PER_RUN, RUNS, authorize, require
from expand import FIVE, collect, extend, load, sha


def vectors(points):
    coords = np.array(points, dtype=float)
    require(
        coords.ndim == 2 and coords.shape[1] == 2 and np.isfinite(coords).all(),
        "incomplete history",
    )
    a, d = np.radians(coords).T
    require(
        ((a >= 0) & (a < 2 * np.pi) & (abs(d) <= np.pi / 2)).all(),
        "invalid sky coordinates",
    )
    return np.column_stack([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])


def history(prior, work):
    ledgers = load(FIVE / "summary.json")["ledger_sha256"]
    for name, expected in ledgers.items():
        require(sha(prior / name) == expected, "previous archive changed")
    positions = load(prior / "physical/exclusions.json")
    for snapshot in (prior / "history.json", work.parent / "history.json"):
        record = load(snapshot)
        for field in ("reserved", "previous", "current"):
            require(record[field], "missing positions")
            positions.extend(record[field])
    for rows in (
        load(prior / "physical/roster.json")["scenes"],
        load(prior / "blends/inventory.json")["rows"],
    ):
        positions.extend([x["ra"], x["dec"]] for x in rows if "ra" in x)
    positions.extend(
        x["center"] for x in load(prior / "motion/inventory.json")["blocks"]
    )
    return cKDTree(vectors(positions))


def retained(rows, tree):
    coords = vectors([(r["ra"], r["dec"]) for r in rows])
    require(
        len({r["uid"] for r in rows}) == len(rows)
        and not cKDTree(coords).query_pairs(2 * np.sin(np.radians(180 / 7200))),
        "non-unique host or field",
    )
    held = tree.query(coords)[0] <= 2 * np.sin(np.radians(360 / 7200))
    groups = {name: [] for name in RUNS}
    rejected = Counter()
    for r, close in zip(rows, held, strict=True):
        if r.get("status", "eligible") != "eligible":
            rejected[r["status"]] += 1
        elif close or (260 < r["ra"] < 325 and 25 < r["dec"] < 65):
            rejected["field_or_history"] += 1
        else:
            groups[r["run"]].append(r)
    return groups, dict(rejected)


def enroll(prior, work):
    tree = history(prior, work)
    old = prior / "transit"
    collect.main(old.resolve(), True)
    first = load(old / "inventory.json")["rows"]
    fresh = extend(prior, work, True)
    candidates, held = retained(first + fresh, tree)
    chosen = {k: rows[:PER_RUN] for k, rows in candidates.items()}
    counts = {k: len(rows) for k, rows in candidates.items()}
    print("Eligible by run", counts, "held", held, flush=True)
    authorize({k: [r["uid"] for r in rows] for k, rows in chosen.items()})
    admission = {
        "available": counts,
        "held": held,
        "entered": {k: len(v) for k, v in chosen.items()},
        "history_sha256": sha(work.parent / "history.json"),
        "inventory_sha256": sha(work / "inventory.json"),
    }
    prefix = {x["uid"] for x in first}
    return admission, [
        (r, (old if r["uid"] in prefix else work) / "fits" / r["file"])
        for run in RUNS
        for r in chosen[run]
    ]
