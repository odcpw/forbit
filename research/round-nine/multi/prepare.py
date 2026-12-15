"""Extend the original matched scenes in absolute barycentric time. Private I/O only."""

import argparse
import io
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from astropy.coordinates import angular_separation
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sectors import EIGHT, HERE, roster, select

# isort: split
import population
from archive import BIN, D, series
from spoc import load, require, sha, write
from validate import digest

population.D = D


def timing(path, t):
    """Restore the time origin of the inherited quality cuts. Check every bin against raw timestamps."""
    with fits.open(path, memmap=False) as h:
        header = h[1].header
        require(
            header["TIMEREF"] == "SOLARSYSTEM"
            and header["TIMESYS"] == "TDB"
            and header["BJDREFI"] == 2457000
            and header["BJDREFF"] == header.get("TIMEZERO", 0) == 0
            and header["TIMEUNIT"] == "d"
            and header["TIMEPIXR"] == 0.5,
            "time scale",
        )
        a = h[1].data
        cadence = a["CADENCENO"].astype(int)
        y = a["PDCSAP_FLUX"]
        x = a["TIME"].astype(float)
        keep = (a["QUALITY"] == 0) & np.isfinite(x) & np.isfinite(y) & (y > 0)
        group = (cadence - cadence[0]) // BIN
        # Sum valid timestamps relative to the first valid timestamp, in cadence-number bins.
        epoch = x[keep][0]
        counts = np.bincount(group[keep])
        avgs = (
            epoch
            + np.bincount(group[keep], weights=x[keep] - epoch)[counts == BIN] / BIN
        )
        # The inherited native cadence interval check can also exclude bins.
        ind = np.flatnonzero(((cadence - cadence[0]) % BIN == 0) & keep)
        ind = ind[np.isin(group[ind], np.flatnonzero(counts == BIN))]
        valid = np.all(
            np.abs(np.diff(x[ind[:, None] + np.arange(BIN)], axis=1) * 86400 - 120) < 1,
            axis=1,
        )
        require(len(avgs) == len(valid), "unmatched bins")
        avgs = avgs[valid]
        require(
            len(t) == len(avgs) and np.max(np.abs(t - (avgs - avgs[0]))) < 1e-9,
            "wrong bin timestamps",
        )
        return float(avgs[0]), np.deg2rad(
            [h[0].header["RA_OBJ"], h[0].header["DEC_OBJ"]]
        )


def follow(row, raw_hash, root, start, xy):
    if raw_hash is None:
        return "unavailable", None
    sector, tic, name = row
    path = root / "fits" / name
    b = series(path, sector, tic, raw_hash)
    if b is None:
        return "sampling", None
    _, time, flux = b
    origin, other = timing(path, time)
    if angular_separation(*xy, *other) > np.deg2rad(10 / 3600):
        return "position", None
    return "used", (time + (origin - start), flux)


def prepare(old, root, output):
    for folder in (root, output):
        require(
            not folder.resolve().is_relative_to(HERE.parents[2]),
            "private directory required",
        )
    rows = roster(old)
    ids = select(old, root, rows)
    receipts = load(root / "receipts.json")
    require(
        receipts["selection"] == sha((root / "selection.json").read_bytes()),
        "wrong observations",
    )
    second = {x[1]: (x, h) for x, h in zip(ids, receipts["files"], strict=True)}
    files = {
        (s, k): old / "fits" / name
        for s, k, name in load(old / "selection.json")["rows"]
    }
    lock = load(EIGHT / "lock.json")
    draws = load(old / "draws.json")
    require(digest(draws) == lock["seeds"], "changed injection keys")
    cases = {}
    labels = []
    prepared = {}
    status = Counter()
    output.mkdir(parents=True, exist_ok=False)
    for seed, (run, k, _, t, y) in zip(draws, rows, strict=True):
        count = len(t)
        if k in second:
            origin, xy = timing(files[(int(run[1:]), k)], t)
            state, extra = follow(*second[k], root, origin, xy)
            if extra is not None:
                require(extra[0][0] > t[-1] + D, "overlap")
                t = np.concatenate((t, extra[0]))
                y = np.concatenate((y, extra[1]))
        else:
            state = "no_listing"
        status[state] += 1
        scenes = population.scenes(int(seed, 16), t, y)
        taglist = []
        sample = {}
        for kind, label in [("natural_single", "single"), ("natural_pair", "pair")]:
            tag = digest([kind, seed])[:32]
            name, obs = next(scenes)
            require(name == kind, "scene mismatch")
            # Check that the earlier segment matches the exact round-eight input bytes.
            before = {**obs, "t": obs["t"][:count], "y": obs["y"][:count]}
            buf = io.BytesIO()
            np.savez(buf, **before)
            cases[tag] = sha(buf.getvalue())
            taglist.append(tag)
            sample[label] = obs["y"]
        # On a third paired scene shift the late secondary by exactly one bin.
        # Using the seed again preserves the original depths, clock and ingress.
        if len(t) > count:
            delay = D if int(digest(["late", seed]), 16) % 2 else -D
            offset = population.scenes(int(seed, 16), t[count:] - delay, y[count:])
            primary = next(offset)[1]["y"]
            both = next(offset)[1]["y"]
            sample["shifted_late"] = sample["single"][count:] + (both - primary)
        else:
            sample["shifted_late"] = np.empty(0)
        labels.append([run, *taglist])
        path = output / (taglist[-1] + ".npz")
        np.savez(path, t=t, n=count, first=obs["first"], second=obs["second"], **sample)
        prepared[taglist[-1]] = sha(path.read_bytes())
    require(
        digest(cases) == lock["cases"] and digest(sorted(labels)) == lock["labels"],
        "original scene drift",
    )
    record = {
        "cases": prepared,
        "disposition": dict(status),
        "receipts": sha((root / "receipts.json").read_bytes()),
    }
    write(output / "cases.json", record)
    print("Archive commitment", digest(record), dict(status), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for item in ("old", "root", "output"):
        parser.add_argument(item, type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    prepare(**vars(args))
