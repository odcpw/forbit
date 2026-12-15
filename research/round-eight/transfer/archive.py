"""Freeze the prior sky mask, check original SPOC files and prepare TESS backgrounds."""

import argparse
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path[:0] = [str(HERE), str(BASE / "round-six/transit")]
from design import PER_RUN, plan
from enroll import vectors
from spoc import SECTORS, load, require, sha, targets, write

BIN = 13
D = BIN * 120 / 86400
RUNS = tuple(f"S{s:03d}" for s in SECTORS)


def freeze(work, five, six, seven, motion):
    """Make a compact private veto record. The station needs only its frozen copy."""
    prior = load(BASE / "round-five/summary.json")
    for key, value in prior["ledger_sha256"].items():
        require(sha((five / key).read_bytes()) == value, "prior record changed")
    lock = load(BASE / "round-six/transit/lock.json")["admission"]
    require(
        sha((six / "transit/inventory.json").read_bytes()) == lock["inventory_sha256"]
        and sha((six / "history.json").read_bytes()) == lock["history_sha256"],
        "sixth study changed",
    )
    blocked = {int(x["host"]) for x in load(five / "blends/selection.json")["ids"]}
    avoid = load(five / "physical/exclusions.json")
    require(
        sha((five / "physical/exclusions.json").read_bytes())
        == load(five / "physical/roster.json")["previous_sha"],
        "changed exclusions",
    )
    for path in (five, six, seven, work):
        h = load(path / "history.json")
        require(
            h["ids"] and h["previous"] and h["reserved"] and h["current"],
            "empty history",
        )
        blocked.update(map(int, h["ids"]))
        avoid.extend(h["previous"] + h["reserved"] + h["current"])
    for path in (
        five / "physical/roster.json",
        five / "blends/inventory.json",
        five / "transit/inventory.json",
        six / "transit/inventory.json",
    ):
        data = load(path)
        for row in data.get("scenes", data.get("rows", [])):
            if "ra" in row:
                avoid.append([row["ra"], row["dec"]])
            if row.get("tic"):
                blocked.add(int(row["tic"]))
    avoid.extend(load(seven / "physical/spent.json"))
    avoid.append(load(seven / "transit/probe-position.json"))
    # Include even rejected or surplus K2 products, independently of their latitude.
    previous = sorted((seven / "transit/fits").glob("*.fits"))
    require(len(previous) == 1540, "incomplete K2 archive")
    for path in previous:
        h = fits.getheader(path)
        avoid.append([h["RA_OBJ"], h["DEC_OBJ"]])
    fields = load(motion / "proposals.json")
    require(len(fields) == 128, "incomplete new motion mask")
    for study in (five, seven):
        fields.extend(
            x["center"] for x in load(study / "motion/selection.json")["choices"]
        )
    for path in (
        five / "motion/history.json",
        seven / "motion/recent.json",
        motion / "recent.json",
    ):
        fields.extend(row[:2] for row in load(path)["used"])

    def unique(points):
        return sorted(set(map(tuple, points)))

    write(
        work / "mask.json",
        {
            "ids": sorted(blocked),
            "positions": unique(avoid),
            "fields": unique(fields),
            "history": sha((work / "history.json").read_bytes()),
        },
    )


def series(path, s, key, expected):
    raw = path.read_bytes()
    require(sha(raw) == expected, "changed product")
    with fits.open(path, memmap=False) as doc:
        h = doc[0].header
        ext = doc[1].header
        require(
            h["TELESCOP"] == "TESS"
            and h["SECTOR"] == s
            and h["TICID"] == ext["TICID"] == int(key)
            and ext["EXTNAME"] == "LIGHTCURVE"
            and ext["TIMESYS"] == "TDB"
            and abs(ext["TIMEDEL"] * 86400 - 120) < 1e-4,
            "identity or cadence",
        )
        # TESS supplies CHECKSUM without a separate DATASUM on these products.
        end = 0
        for hdu in doc:
            info = hdu.fileinfo()
            require(
                info["hdrLoc"] == end and "CHECKSUM" in hdu.header,
                "missing HDU or checksum",
            )
            start = end
            end = info["datLoc"] + info["datSpan"]
            v = int(np.frombuffer(raw[start:end], dtype=">u4").sum(dtype=np.uint64))
            while v > 0xFFFFFFFF:
                v = (v & 0xFFFFFFFF) + (v >> 32)
            require(v == 0xFFFFFFFF, "bad HDU checksum")
        require(end == len(raw), "FITS length mismatch")
        a = doc[1].data
        t = a["TIME"].astype(float)
        y = a["PDCSAP_FLUX"].astype(float)
        ids = a["CADENCENO"].astype(int)
        require(np.all(np.diff(ids) > 0), "bad cadence order")
        ok = (a["QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
        starts = np.flatnonzero((ids - ids[0]) % BIN == 0)
        arr = starts[starts <= len(t) - BIN, None] + np.arange(BIN)
        keep = ok[arr].all(axis=1) & (np.diff(ids[arr], axis=1) == 1).all(axis=1)
        keep &= (abs(np.diff(t[arr], axis=1) * 86400 - 120) < 1).all(axis=1)
        bins = arr[keep]
        if len(bins) < 820:
            return None
        tx = t[bins].mean(axis=1)
        if np.ptp(tx) < 20 or np.min(np.diff(tx)) < 0.99 * D:
            return None
        z = y[bins].mean(axis=1)
        return (h["RA_OBJ"], h["DEC_OBJ"]), tx - tx[0], z / np.median(z) - 1


def admit(work):
    # Pre-injection commitments. Another roster requires its own new protocol.
    require(
        sha((work / "selection.json").read_bytes())
        == "aa4b2e2fbbd3b4ab74b3a036a23056145c2f604efecdcd564f7a5bbfa2f97ae9"
        and sha((work / "mask.json").read_bytes())
        == "0f5be6ffc5df3fba3116c32ec92830958ae839f1cc984063d09499273d33672a",
        "different sample or exclusion mask",
    )
    selection = targets(work)
    require(selection == load(work / "selection.json"), "roster changed")
    receipts = load(work / "receipts.json")
    require(
        receipts["selection"] == sha((work / "selection.json").read_bytes()),
        "wrong manifest",
    )
    mask = load(work / "mask.json")
    require(
        mask["history"] == sha((work / "history.json").read_bytes()), "history drift"
    )
    tree = cKDTree(vectors(mask["positions"]))
    fields = cKDTree(vectors(mask["fields"]))
    blocked = set(mask["ids"])
    pole = np.array([0, -np.sin(np.radians(23.439)), np.cos(np.radians(23.439))])
    seen, used, groups = set(), [], []
    counts, held = Counter(), Counter()

    def near(degrees):
        return 2 * np.sin(np.radians(degrees) / 2)

    for (s, k, name), raw_hash in zip(
        selection["rows"], receipts["files"], strict=True
    ):
        if raw_hash is None:
            held["missing"] += 1
            continue
        data = series(work / "fits" / name, s, k, raw_hash)
        if data is None:
            held["sampling"] += 1
            continue
        (ra, dec), t, y = data
        v = vectors([(ra, dec)])[0]
        run = f"S{s:03d}"
        if abs(v @ pole) <= np.sin(np.radians(15)) or (
            260 < ra < 325 and 25 < dec < 65
        ):
            held["field"] += 1
        elif (
            int(k) in blocked
            or tree.query(v)[0] <= near(0.1)
            or fields.query(v)[0] <= near(0.4)
        ):
            held["history"] += 1
        elif int(k) in seen or (
            used and np.any(np.asarray(used) @ v >= np.cos(np.radians(0.05)))
        ):
            held["neighbor"] += 1
        elif counts[run] >= PER_RUN:
            held["surplus"] += 1
        else:
            seen.add(int(k))
            used.append(v)
            counts[run] += 1
            groups.append((run, k, raw_hash, t, y))
    print("Admission", dict(counts), dict(held), flush=True)
    require(
        counts == dict.fromkeys(RUNS, PER_RUN)
        and len(seen) == 1050
        and len({sha(y.tobytes()) for _, _, _, _, y in groups}) == 1050
        and plan()["joint_floor"] >= 0.90,
        "admission failed",
    )
    return groups, {
        "entered": dict(counts),
        "held": dict(held),
        "mask": sha((work / "mask.json").read_bytes()),
        "receipts": sha((work / "receipts.json").read_bytes()),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for key in ("work", "five", "six", "seven", "motion"):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    os.umask(0o077)
    require(
        not args.work.resolve().is_relative_to(BASE.parent), "private path required"
    )
    freeze(**vars(args))
