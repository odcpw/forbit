"""Select the first qualifying stars in a committed order, without examining recovery."""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from collect import CAMPAIGNS, PRIOR, acquire

# isort: split
from acquire import load, name, require, sha
from trial import digest, history, series, unit


def enroll(five, six, seven, eight):
    work = eight / "joint"
    exclusion = history(five, six, seven / "transit")
    lock = load(PRIOR / "lock.json")
    require(
        digest(exclusion) == lock["admission"]["history"], "incomplete prior history"
    )
    old = seven / "transit"
    require(
        sha((old / "receipts.json").read_bytes()) == lock["admission"]["receipts"],
        "prior receipts",
    )
    receipt = load(old / "receipts.json")
    require(
        sha((old / "selection.json").read_bytes()) == receipt["selection"],
        "prior selection",
    )
    used = set(load(work / "used.json"))
    for (c, k), r in zip(
        load(old / "selection.json")["rows"], receipt["rows"], strict=True
    ):
        used.add(k)
        path = old / "fits" / name(c, k)
        require(sha(path.read_bytes()) == r["sha"], "previous field changed")
        h = fits.getheader(path)
        exclusion.append([h["RA_OBJ"], h["DEC_OBJ"]])
    live = load(eight / "history.json")
    for key in ("previous", "reserved", "current"):
        require(len(live[key]) > 0, "empty exposure")
        exclusion.extend(live[key])
    sky = cKDTree(unit(*np.array(exclusion).T))
    selected = acquire.select(work, True)
    archive = load(work / "receipts.json")
    require(
        archive["selection"] == sha((work / "selection.json").read_bytes()),
        "selection drift",
    )
    pole = np.array([0, -np.sin(np.radians(23.439)), np.cos(np.radians(23.439))])
    groups, xyz = [], []
    counts, held = Counter(), Counter()
    for (c, k), r in zip(selected, archive["rows"], strict=True):
        if "sha" not in r:
            held["missing"] += 1
            continue
        s = series(work / "fits" / name(c, k), c, k, r)
        if s is None:
            held["sampling"] += 1
            continue
        ra, dec, t, y = s
        v = unit(ra, dec)
        if (
            k in used
            or abs(v @ pole) > np.sin(np.radians(10))
            or (260 < ra < 325 and 25 < dec < 65)
            or sky.query(v)[0] <= 2 * np.sin(np.radians(0.05))
        ):
            held["history_or_field"] += 1
        elif xyz and np.any(np.asarray(xyz) @ v >= np.cos(np.radians(0.05))):
            held["neighbor"] += 1
        elif counts[c] >= 150:
            held["surplus"] += 1
        else:
            xyz.append(v)
            counts[c] += 1
            used.add(k)
            groups.append((c, k, t, y, r["sha"]))
    print("Admission", dict(counts), dict(held), flush=True)
    require(
        counts == dict.fromkeys(CAMPAIGNS, 150) and len(groups) == 1050,
        "insufficient sample",
    )
    return groups, {
        "entered": {str(c): v for c, v in counts.items()},
        "held": dict(held),
        "receipts": sha((work / "receipts.json").read_bytes()),
        "sky": digest(exclusion),
        "used": sha((work / "used.json").read_bytes()),
        "enrollment": digest([[c, k, h] for c, k, _, _, h in groups]),
    }


if __name__ == "__main__":
    enroll(*map(Path, sys.argv[1:]))
