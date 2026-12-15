"""Enrollment and one-use custodian for a K2 search with no supplied periods."""

import argparse
import os
import secrets
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path[:0] = [
    str(HERE),
    str(BASE / "round-six/transit"),
    str(BASE / "round-three/blind"),
]
import population
from acquire import CAMPAIGNS, load, name, require, save, select, sha
from design import PER_RUN, plan
from outcome import digest, sources

DT = 1765.46 / 86400
population.D = DT


def history(old, six, work):
    require(
        sha((six / "history.json").read_bytes())
        == load(BASE / "round-six/transit/lock.json")["admission"]["history_sha256"],
        "previous sky mask changed",
    )
    coords = []
    for root in (old, six, work.parent):
        for key in ("previous", "reserved", "current"):
            x = load(root / "history.json")[key]
            require(len(x) > 0, "incomplete exclusions")
            coords.extend(x)
    for k, v in load(BASE / "round-five/summary.json")["ledger_sha256"].items():
        require(sha((old / k).read_bytes()) == v, "old history drift")
    phy = load(old / "physical/roster.json")
    require(
        sha((old / "physical/exclusions.json").read_bytes()) == phy["previous_sha"],
        "exclusions changed",
    )
    require(
        sha((six / "transit/inventory.json").read_bytes())
        == load(BASE / "round-six/transit/lock.json")["admission"]["inventory_sha256"],
        "CoRoT archive changed",
    )
    coords += load(old / "physical/exclusions.json") + load(
        work.parent / "physical/spent.json"
    )
    for rows in (
        phy["scenes"],
        load(old / "blends/inventory.json")["rows"],
        load(old / "transit/inventory.json")["rows"],
        load(six / "transit/inventory.json")["rows"],
    ):
        coords.extend([r["ra"], r["dec"]] for r in rows if "ra" in r)
    coords.extend(r["center"] for r in load(old / "motion/inventory.json")["blocks"])
    coords.append(load(work / "probe-position.json"))
    return coords


def unit(a, d):
    a, d = np.radians([a, d])
    return np.array([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)]).T


def series(path, c, k, info):
    raw = path.read_bytes()
    require(sha(raw) == info["sha"], "changed FITS")
    with fits.open(path, memmap=False) as h:
        head = h[0].header
        require(
            head["MISSION"] == "K2"
            and head["KEPLERID"] == int(k)
            and head["CAMPAIGN"] == c
            and head["OBSMODE"] == "long cadence"
            and abs(h[1].header["TIMEDEL"] - DT) < 1e-6,
            "identity or cadence mismatch",
        )
        # These K2 products carry CHECKSUM without DATASUM. Verify the
        # original padded bytes of each HDU, including the header.
        end = 0
        for unit_ in h:
            meta = unit_.fileinfo()
            require(
                "CHECKSUM" in unit_.header and meta["hdrLoc"] == end,
                "missing checksum or gap",
            )
            start = end
            end = meta["datLoc"] + meta["datSpan"]
            acc = int(np.frombuffer(raw[start:end], dtype=">u4").sum(dtype=np.uint64))
            while acc > 0xFFFFFFFF:
                acc = (acc & 0xFFFFFFFF) + (acc >> 32)
            require(acc == 0xFFFFFFFF, "invalid HDU checksum")
        require(end == len(raw), "FITS length mismatch")
        ra, dec = float(head["RA_OBJ"]), float(head["DEC_OBJ"])
        require(0 <= ra < 360 and -90 <= dec <= 90, "invalid position")
        a = h[1].data
        t, y = a["TIME"].astype(float), a["PDCSAP_FLUX"].astype(float)
        mask = (a["SAP_QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
        t, y = t[mask], y[mask]
    if len(t) < 1900 or not np.all(np.diff(t) > 0) or np.ptp(t) < 60:
        return None
    return ra, dec, t - t[0], y / np.median(y) - 1


def enroll(old, six, work):
    positions = history(old, six, work)
    sky = cKDTree(unit(*np.array(positions).T))
    rows = select(work, True)
    receipts = load(work / "receipts.json")
    require(
        receipts["selection"] == sha((work / "selection.json").read_bytes()),
        "selection mismatch",
    )
    ids = set()
    used = []
    counts = Counter()
    reason = Counter()
    groups = []
    pole = np.array([0, -np.sin(np.radians(23.439)), np.cos(np.radians(23.439))])
    for (c, k), r in zip(rows, receipts["rows"], strict=True):
        if "sha" not in r:
            reason["missing"] += 1
            continue
        data = series(work / "fits" / name(c, k), c, k, r)
        if data is None:
            reason["sampling"] += 1
            continue
        ra, dec, t, y = data
        v = unit(ra, dec)
        if (
            (260 < ra < 325 and 25 < dec < 65)
            or abs(v @ pole) > np.sin(np.radians(10))
            or sky.query(v)[0] <= 2 * np.sin(np.radians(360 / 7200))
        ):
            reason["prior_or_field"] += 1
        elif k in ids or (
            used and np.any(np.asarray(used) @ v >= np.cos(np.radians(0.05)))
        ):
            reason["neighbor"] += 1
        elif counts[c] >= PER_RUN:
            reason["surplus"] += 1
        else:
            ids.add(k)
            used.append(v)
            counts[c] += 1
            groups.append((c, k, t, y, r["sha"]))
    print("Admission", dict(counts), dict(reason), flush=True)
    require(
        counts == dict.fromkeys(CAMPAIGNS, PER_RUN)
        and len(ids) == 1050
        and plan()["joint_floor"] >= 0.90,
        "insufficient enrollment or power",
    )
    return groups, {
        "entered": dict(counts),
        "held": dict(reason),
        "history": digest(positions),
        "receipts": sha((work / "receipts.json").read_bytes()),
        "enrollment": digest([[c, k, h] for c, k, _, _, h in groups]),
    }


def scenes(t, y, seed):
    rng = np.random.default_rng(int(seed, 16))
    p = rng.uniform(1.4, 4.8)
    group = rng.choice(["two", "near", "free"], p=[0.1, 0.1, 0.8])
    q = (
        p
        * {
            "two": 2.0,
            "near": 2 * rng.uniform(0.99, 1.01),
            "free": rng.uniform(1.32, 2.45),
        }[group]
    )
    h, e = rng.uniform(0, p), rng.uniform(0, q)
    w, v = rng.uniform(3, 7, 2) * DT
    first = [p, h, w]
    second = [q, e, v]

    def plant(clock, depth):
        return depth * population.trapezoid(t, clock, 0.0, rng.uniform(0.08, 0.27))

    single = y - plant(first, rng.uniform(0.009, 0.035))
    depth = rng.uniform(0.002, 0.009)
    pair = single - plant(second, depth)
    binary = single - plant([p, h + p * rng.uniform(0.46, 0.54), v], depth)
    return [first, second], str(group), (pair, single, y, binary)


def generate(old, six, work, out, replay):
    require(not out.exists(), "already generated")
    code = sources()
    data, admission = enroll(old, six, work)
    seeds = work / "draws.json"
    if not replay:
        require(not seeds.exists(), "no reroll")
        save(seeds, [secrets.token_hex(32) for row in data])
    draws = load(seeds)
    require(len(draws) == len(set(draws)) == len(data), "missing or reused seeds")
    folder = out / "inputs"
    folder.mkdir(parents=True)
    cases = {}
    labels = []
    for (c, _, t, y, _), seed in zip(data, draws, strict=True):
        truth, group, arrays = scenes(t, y, seed)
        tags = []
        for i, obs in enumerate(arrays):
            tag = sha(f"{seed}/{i}".encode())[:32]
            require(tag not in cases, "duplicate tag")
            path = folder / (tag + ".npz")
            np.savez(path, t=t, y=obs)
            cases[tag] = sha(path.read_bytes())
            tags.append(tag)
        labels.append([c, group, truth, tags])
    lock = {
        "admission": admission,
        "sources": code,
        "draws": digest(draws),
        "cases": digest(cases),
        "labels": digest(sorted(labels)),
    }
    require(
        sources() == code and (not replay or load(HERE / "lock.json") == lock),
        "generation drift",
    )
    save(out.parent / "labels.json", sorted(labels))
    save(out / "cases.json", cases)
    save(out / "lock.json", lock)
    print("Committed", len(cases), digest(lock))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=["admit", "generate", "replay"])
    for n in ["old", "six", "work"]:
        p.add_argument(n, type=Path)
    a = p.parse_args()
    os.umask(0o077)
    require(
        not a.work.resolve().is_relative_to(BASE.parent), "private storage required"
    )
    if a.stage == "admit":
        enroll(a.old, a.six, a.work)
    else:
        import fcntl

        with (a.work / ".lock").open("a") as fd:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            generate(a.old, a.six, a.work, a.work / "anonymous", a.stage == "replay")
