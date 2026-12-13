"""Metadata-only TESS SPOC reservation. Never fetch or inspect a light curve."""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import numpy as np
from scipy.spatial import cKDTree

GOAL = {"planet": 300, "false_positive": 300, "binary": 200, "comparison": 200}
RADIUS = 90
PROTOCOL = {
    "mission": "TESS SPOC 120s",
    "group_sizes": GOAL,
    "selection": "Single CP or KP and FP at 1.2–7 d. Villanova binaries independent of period. Other targets are unlabelled comparisons.",
    "training": "First listed sector in 1–88. Fit one period, epoch and duration using only this sector.",
    "test": "First listed sector through 108 at least 20 sectors later. Test only this fixed prediction. Require three sampled events per sector.",
    "primary": "Correct period to 0.02 percent after all vetoes. Exact one-sided paired sign test on discordant planet hosts at alpha 0.025.",
    "guards": "At least 90 percent usable in every group. No net increase in any negative group. No net loss on paired injections.",
    "scope": "Enrollment only. Before opening flux recheck exposure and freeze both TESS implementations, product identities, cuts and injection seed. One use. No substitution. Cannot authorize a Kepler change.",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def xyz(coords):
    a, d = np.deg2rad(np.array(coords, float)).T
    return np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))


def near(coords, used):
    if not len(used):
        raise ValueError("Missing prior fields")
    return cKDTree(xyz(used)).query(xyz(coords))[0] <= 2 * np.sin(
        np.deg2rad(RADIUS / 7200)
    )


def exposure(db, data):
    """Previously extracted fields and lab targets. Kepler footprint excluded separately."""
    sky = [p for (s,) in db.execute("select sky from tile_ref") for p in json.loads(s)]
    if not sky:
        raise ValueError("Missing tile references")
    for (h,) in db.execute("select digest from lab_result").fetchall():
        e = json.loads((data / "lab" / (h + ".json")).read_bytes())["evidence"]
        for a in (e, e.get("lead"), e.get("row"), e.get("track")):
            if a and a.get("ra") is not None and a.get("dec") is not None:
                sky.append([float(a["ra"]), float(a["dec"])])
    return sky


def verify(panel, used, require_full=True):
    rows = panel["roster"]
    coords = [v["sky"] for v in rows]
    if len(set(v["tic"] for v in rows)) != len(rows) or near(coords, used).any():
        raise ValueError("Duplicate or previously inspected host")
    if cKDTree(xyz(coords)).query_pairs(2 * np.sin(np.deg2rad(RADIUS / 7200))):
        raise ValueError("Overlapping apertures")
    if any(not (1 <= v["train"] <= v["test"] - 20 <= 88) for v in rows):
        raise ValueError("Incorrect sector separation")
    counts = Counter(v["group"] for v in rows)
    if counts != panel["enrolled"] or counts - Counter(GOAL) or panel["protocol"] != PROTOCOL:
        raise ValueError("Roster or protocol changed")
    if require_full and counts != GOAL:
        raise ValueError("Insufficient enrollment or changed protocol")


def freeze(folder, used):
    # Public metadata only. No disposition, ephemeris or TIC priority goes to the detector.
    src = folder / "toi"
    by_tic = defaultdict(list)
    with src.open() as f:
        for row in csv.DictReader(f):
            by_tic[int(row["tid"])].append(row)
    binaries = set()
    files = [src]
    for i in range(1, 47):
        page = folder / "tesseb" / str(i)
        files.append(page)
        ids = re.findall('href="([0-9]{10})"', page.read_text())
        if not ids:
            raise ValueError("Missing Villanova page")
        binaries.update(map(int, ids))
    if len(binaries) < 4500 or len(by_tic) < 6000:
        raise ValueError("Incomplete catalogue")
    first = {}
    pairs = {}
    for sector in range(1, 109):
        (path,) = (folder / "targets").glob(f"all_targets_S{sector:03d}_v*.csv")
        files.append(path)
        with path.open() as f:
            count = 0
            for row in csv.DictReader(line for line in f if not line.startswith("#")):
                count += 1
                tic = int(row["TICID"])
                first.setdefault(tic, (sector, float(row["RA"]), float(row["Dec"])))
                if sector - first[tic][0] >= 20:
                    pairs.setdefault(tic, sector)
            if count < 9000:
                raise ValueError("Partial target list")
    eligible = []
    for tic, second in pairs.items():
        start, ra, dec = first[tic]
        if 277 <= ra <= 305 and 34 <= dec <= 55:
            continue
        entries = by_tic.get(tic, [])
        kind = "comparison"
        if tic in binaries:
            if any(v["tfopwg_disp"] != "FP" for v in entries):
                continue
            kind = "binary"
        elif entries:
            r = entries[0]
            if len(entries) != 1 or not 1.2 <= float(r["pl_orbper"] or 0) <= 7:
                continue
            kind = {"CP": "planet", "KP": "planet", "FP": "false_positive"}.get(
                r["tfopwg_disp"]
            )
            if not kind:
                continue
        eligible.append(
            dict(tic=tic, group=kind, sky=[ra, dec], train=start, test=second)
        )
    reject = near([x["sky"] for x in eligible], used)
    pool = [x for x, bad in zip(eligible, reject) if not bad]
    pool.sort(key=lambda x: hashlib.sha256(f"spoc-1/{x['tic']}".encode()).digest())
    chosen = []
    counts = Counter()
    for row in pool:
        k = row["group"]
        if counts[k] >= GOAL[k]:
            continue
        if chosen and near([row["sky"]], [x["sky"] for x in chosen])[0]:
            continue
        counts[k] += 1
        chosen.append(row)
        if counts == GOAL:
            break
    return dict(
        protocol=PROTOCOL,
        sources={str(p.relative_to(folder)): sha(p) for p in files},
        prior_positions=len(used),
        prior_rejected=int(reject.sum()),
        eligible=Counter(x["group"] for x in pool),
        enrolled=counts,
        roster=chosen,
        ready_for_validation=False,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("out", type=Path)
    a = parser.parse_args()
    used = json.loads((a.folder / "used.json").read_bytes())
    panel = freeze(a.folder, used)
    panel["exposure_sha256"] = sha(a.folder / "used.json")
    verify(panel, used, require_full=False)
    with a.out.open("x") as f:
        json.dump(panel, f, sort_keys=True, allow_nan=False)
    print(sha(a.out), panel["eligible"], panel["enrolled"])
    if panel["enrolled"] != GOAL:
        print(
            "Reservation only. Enrollment shortfall",
            dict(Counter(GOAL) - panel["enrolled"]),
        )
