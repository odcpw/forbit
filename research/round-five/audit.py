"""Combine private coverage ledgers without fitting any events or opening a trial."""

import argparse
import json
import subprocess
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "motion"))
from collect import TARGET
from support import assess

sys.path.insert(0, str(HERE.parent / "round-four"))
from power import design

ARC = np.pi / 648000


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def sky(coords):
    pairs = np.asarray(coords, dtype=float)
    if pairs.ndim != 2 or pairs.shape[1] != 2 or not np.isfinite(pairs).all():
        raise ValueError("invalid position history")
    a, d = (pairs * np.pi / 180).T
    if np.any((a < 0) | (a >= 2 * np.pi) | (abs(d) > np.pi / 2)):
        raise ValueError("coordinate out of bounds")
    return np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))


def position(row):
    return row["ra"], row["dec"]


def limit(seconds):
    return 2 * np.sin(seconds * ARC / 2)


def linked_detectors(folder, row, event):
    """Detect shifts in camera/CCD assignment. This does not establish roll."""
    path = folder / "xml" / row["file"]
    if digest(path) != row["sha256"]:
        raise ValueError("XML digest mismatch")
    root = ET.parse(path).getroot()
    (planet,) = [
        p
        for p in root.findall("{*}planetResults")
        if int(p.get("planetNumber")) == event
    ]
    detectors = set()
    for d in planet.findall("{*}differenceImageResults"):
        if int(d.get("sector")) in row["sectors"]:
            chip = d.find("{*}ccd")
            camera, ccd = int(chip.get("cameraNumber")), int(chip.get("ccdNumber"))
            if not (1 <= camera <= 4 and 1 <= ccd <= 4):
                raise ValueError("invalid detector")
            detectors.add((camera, ccd))
    return len(detectors) > 1


def audit(root):
    # Recompute the individual inventories before trusting their derived counts.
    # Isolated processes keep the instrument-specific readers independent.
    for lane in ("transit", "physical", "motion", "blends"):
        subprocess.run(
            [
                sys.executable,
                "-BI",
                str(HERE / lane / "collect.py"),
                "--root",
                str(root / lane),
                "--check" if lane == "transit" else "--offline",
            ],
            stdout=subprocess.DEVNULL,
            check=True,
        )
    history = read(root / "history.json")
    ids = set(history["ids"])
    if not ids or len(history["ids"]) != len(history["reserved"]):
        raise ValueError("incomplete benchmark history")
    extra = read(root / "physical/exclusions.json")
    previous = cKDTree(
        sky(history["current"] + history["previous"] + history["reserved"] + extra)
    )

    def hold(row):
        a, d = position(row)
        return (
            str(row.get("tic")) in ids
            or (260 < a < 325 and 25 < d < 65)
            or previous.query(sky([(a, d)])[0])[0] <= limit(360)
        )

    tr = read(root / "transit/inventory.json")
    stars = [r for r in tr["rows"] if r["status"] == "eligible"]
    transits = cKDTree(sky(list(map(position, stars))))
    if (
        transits.query_pairs(limit(180))
        or len({x["uid"] for x in stars}) != len(stars)
        or tr["roster_sha256"] != digest(root / "transit/selection.json")
    ):
        raise ValueError("transit roster mismatch")
    retained = Counter(r["run"] for r in stars if not hold(r))
    runs = sorted({r["run"] for r in tr["rows"]})
    transit = {
        "coverage": len(stars),
        "held": len(stars) - sum(retained.values()),
        "remaining": sum(retained.values()),
        "runs": {k: retained[k] for k in runs},
        "balanced_capacity": min(retained[k] for k in runs) * len(runs),
    }

    plan = read(HERE.parent / "round-four/blind/plan.json")
    capacity = transit["balanced_capacity"]
    if capacity:
        plan["samples"]["hosts"] = capacity
        transit["illustrative_iid_power_floor"] = round(
            design(plan)["joint_power_floor"], 6
        )
    folder = root / "physical"
    physical = read(folder / "roster.json")
    scenes = physical["scenes"]
    coords = cKDTree(sky(list(map(position, scenes))))
    if coords.query_pairs(limit(360)) or physical["previous_sha"] != digest(
        folder / "exclusions.json"
    ):
        raise ValueError("physical overlap or exclusion history changed")

    def available(r):
        return not hold(r) and transits.query(sky([position(r)])[0])[0] > limit(360)

    usable = [r for r in scenes if available(r)]
    pilot = {x["source"]: x for x in read(folder / "pilot/exposures.json")}
    anchors = read(folder / "pilot/anchors.json")
    rv = {}
    for role in ("binary", "planet"):
        sample = [r for r in usable if r["role"] == role]
        kept = [pilot[r["source"]] for r in sample if r["source"] in pilot]
        rv[role] = {
            "before": sum(r["role"] == role for r in scenes),
            "remaining": len(sample),
            "velocity_rows": sum(len(r["rv_rows"]) for r in sample),
            "eight_distinct_dates": sum(r["eight_dates"] for r in sample),
            "pilot_cubes": sum(len(x["images"]) for x in kept),
            "pilot_gaia_cones": sum(
                "file" in anchors.get(r["source"], {}) for r in sample
            ),
            "pilot_rotated_near_epoch": sum(
                bool(x.get("rotation_and_window")) for x in kept
            ),
        }
    # Do not add overlapping spectra to catalogue RV rows.
    sources = {r["source"] for r in usable if r["role"] == "binary"}
    visits = {}
    for record in read(folder / "spectra/spectra.json")["spectra"].values():
        if record["Target"] in sources:
            visits.setdefault(record["Target"], []).append(int(record["MJD"]))
    rv["binary"]["direct_dr11"] = {
        "records": sum(map(len, visits.values())),
        "hosts": len(visits),
        "two_dates": sum(len(set(x)) >= 2 for x in visits.values()),
        "eight_dates": sum(len(set(x)) >= 8 for x in visits.values()),
    }
    folder = root / "blends"
    images = read(folder / "inventory.json")
    selected = read(folder / "selection.json")["ids"]
    if (
        images["selection_sha256"] != digest(folder / "selection.json")
        or images["history_sha256"] != digest(root / "history.json")
        or len({x["host"] for x in selected}) != len(selected)
    ):
        raise ValueError("event roster mismatch")
    reasons = Counter()
    kept, detectors, sectors, links = Counter(), Counter(), 0, Counter()
    field = []
    for label, row in zip(selected, images["rows"], strict=True):
        if row["file"] != label["file"] or (
            (label["host"] in ids) != (row["status"] == "prior_reservation")
        ):
            raise ValueError("event ledger mismatch")
        if row["status"] != "multi_sector":
            reasons[row["status"]] += 1
            continue
        vector = sky([position(row)])[0]
        if hold(dict(row, tic=label["host"])) or transits.query(vector)[0] <= limit(
            360
        ):
            reasons["field_or_history"] += 1
            continue
        radius, i = coords.query(vector)
        if radius <= limit(360):
            scene = scenes[i]
            if (
                radius <= limit(3)
                and scene["tic"] == label["host"]
                and available(scene)
            ):
                links[label["group"]] += 1
            reasons["near_velocity_sample"] += 1
            continue
        if any(np.linalg.norm(other - vector) <= limit(360) for other in field):
            reasons["near_another_event"] += 1
            continue
        field.append(vector)
        group = label["group"]
        kept[group] += 1
        sectors += len(row["sectors"])
        detectors[group] += int(linked_detectors(folder, row, label["event"]))
    if sum(reasons.values()) + sum(kept.values()) != len(selected):
        raise ValueError("unaccounted host")
    events = {
        "proposed": len(selected),
        "files": images["summary"]["files"],
        "held": dict(reasons),
        "multi_sector_before_sky_filter": images["summary"]["status"].get(
            "multi_sector", 0
        ),
        "remaining": dict(kept),
        "sector_images": sectors,
        "detector_changes": dict(detectors),
        "same_tic_within_three_arcsec_already_in_velocity_sample": dict(links),
    }
    motion = assess(root / "motion")
    blocks = read(root / "motion/inventory.json")
    if (
        motion["attempted"] < motion["candidate_pairs"]
        and motion["geometry_ready"] < TARGET
    ):
        raise ValueError("motion collection in progress")
    centers = [b["center"] for b in blocks["blocks"] if b["status"] == "geometry_ready"]
    if centers:
        sampled = sky(centers)
        if cKDTree(sampled).query_pairs(limit(6 * 3600)):
            raise ValueError("motion field overlap")
        others = cKDTree(np.vstack([previous.data, transits.data, coords.data, *field]))
        motion["within_360_arcsec_of_history_or_other_studies"] = int(
            np.sum(others.query(sampled)[0] <= limit(360))
        )
    ledgers = [
        "history.json",
        "transit/inventory.json",
        "blends/inventory.json",
        "motion/inventory.json",
        "physical/inventory.json",
        "physical/roster.json",
        "physical/receipts.json",
        "physical/pilot/exposures.json",
        "physical/pilot/anchors.json",
        "physical/spectra/spectra.json",
    ]
    return {
        "transit": transit,
        "velocities": rv,
        "events": events,
        "motion": motion,
        "ledger_sha256": {f: digest(root / f) for f in ledgers},
        "blind_trials_started": 0,
        "production_eligible": False,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, required=True)
    print(
        json.dumps(
            audit(p.parse_args().root), indent=2, sort_keys=True, allow_nan=False
        )
    )
