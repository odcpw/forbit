"""Choose one sky cell per field on binary footprint information, before any pixel search."""

import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.ndimage import distance_transform_edt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from survey import RESEARCH, gather, read, save, sha

# isort: split

from linkage import context, extend, geometry, projector, sample, tracks
from reduction import choose

ARMS = ("central", "early", "complete")
PLAN_N = 256
CHECK_N = 2048
SEED = 93631
# One scan cell spans +/- two arcseconds. No two cells overlap.
SITES = np.stack(np.mgrid[-18:19, -18:19], axis=-1).reshape(-1, 2) * 6.0
SITES = SITES[np.argsort(np.sum(SITES**2, axis=1), kind="stable")]


def timing(early, late, center):
    t = [f[0] for visit in early for f in visit[0]]
    ctx = context(t, center)
    return ctx, extend(ctx, t, [f[0] for f in late[0]])


def masks(root, spec, receipts, losses):
    # The timestamp and instrument rules are identical in every arm.
    visits = []
    begin = 0
    for day, position, rows in zip(
        spec["dates"], spec["positions"], spec["rows"], strict=True
    ):
        sub = dict(spec, rows=rows, center=position, dates=[day])
        frames = choose(root, sub, receipts[begin : begin + len(rows)], losses)
        begin += len(rows)
        if frames is None:
            visits.append(None)
            continue
        safe = []
        for f in frames:
            good = np.isfinite(f[2])
            safe.append(distance_transform_edt(np.pad(good, 1))[1:-1, 1:-1] >= 18)
        # All three frames must permit reference subtraction at the aperture.
        joint = np.logical_and.reduce(safe)
        if joint.sum() < 500:
            losses["no_common_apertures"] += 1
            visits.append(None)
            continue
        pixel = projector(spec["center"], position, frames)
        # Discard brightness. The planner can access only binary masks and astrometry.
        times = [(f[0],) for f in frames]
        visits.append(
            (
                times,
                pixel,
                (None, np.broadcast_to(joint, (3, *joint.shape)), None, None),
            )
        )
    return visits


def map_counts(visits, ctx, later, seed):
    # Use the same Monte Carlo states for every site and both optimizers.
    states = sample(seed, np.zeros(2), PLAN_N)
    a = tracks(ctx, *states, truth=True)
    b = tracks(later, *states, truth=True)
    early = []
    complete = []
    # At this stage only translate central paths. Reintegrate exactly on evaluation draws.
    for block in np.array_split(SITES, 18):
        seen = geometry(a, block, visits[:2])[0]
        future = geometry(b, block, visits[2:])[0]
        early.append(seen.reshape(PLAN_N, -1).sum(0))
        complete.append((seen & future).reshape(PLAN_N, -1).sum(0))
    return np.concatenate(early), np.concatenate(complete)


def choose_sites(root, specs, records):
    loss = Counter()
    assignments = []
    status = Counter()
    maps = []
    for i, (spec, recs) in enumerate(zip(specs, records, strict=True)):
        visits = masks(root, spec, recs, loss)
        if not all(visits):
            status["missing_early" if not all(visits[:2]) else "missing_late"] += 1
            assignments.append(None)
            continue
        ctx, later = timing(visits[:2], visits[2], spec["center"])
        early, all_nights = map_counts(visits, ctx, later, SEED + i)
        chosen = [0, int(early.argmax()), int(all_nights.argmax())]
        status["complete_schedule"] += 1
        status["positive_support"] += int(all_nights.max() > 0)
        maps.append([i, early.tolist(), all_nights.tolist()])
        assignments.append(
            {"cells": chosen, "predicted": [int(all_nights[j]) for j in chosen]}
        )
    return {
        "assignments": assignments,
        "status": status,
        "loss": loss,
        "maps": maps,
        "receipts": sha((root / "receipts.json").read_bytes()),
    }


def plan(root, freeze):
    if root.is_relative_to(RESEARCH.parent):
        raise ValueError("private folder required")
    specs, records = gather(root, False)
    value = choose_sites(root, specs, records)
    path = root / "cells.json"
    if freeze and not path.exists():
        save(path, value)
    if value != read(path):
        raise ValueError("coverage plan changed")
    return specs, records, value


def support(visits, ctx, later, loc, seed):
    states = sample(seed, loc, CHECK_N)
    paths = np.concatenate(
        [tracks(c, *states, truth=True) for c in (ctx, later)], axis=1
    )
    return geometry(paths, np.zeros((1, 2)), visits)[0]


def audit(root, specs, records, plan):
    details = []
    total = Counter()
    for i, (spec, recs, item) in enumerate(
        zip(specs, records, plan["assignments"], strict=True)
    ):
        if item is None:
            continue
        visits = masks(root, spec, recs, Counter())
        ctx, later = timing(visits[:2], visits[2], spec["center"])
        valid = [
            support(visits, ctx, later, SITES[k], SEED + 1000 + i)
            for k in item["cells"]
        ]
        counts = {arm: int(q.sum()) for arm, q in zip(ARMS, valid, strict=True)}
        total.update(counts)
        deltas = {}
        for k, reference in enumerate(ARMS[:-1]):
            d = valid[2].astype(int) - valid[k].astype(int)
            deltas[reference] = {
                "gained": int((d == 1).sum()),
                "lost": int((d == -1).sum()),
            }
        details.append(
            {"predicted": item["predicted"], "covered": counts, "complete_vs": deltas}
        )
    info = read(root / "receipts.json")
    missed = plan["loss"].get("missing", 0) - info["saved"]
    losses = {k: v for k, v in plan["loss"].items() if k != "missing"}
    if missed < 0:
        raise ValueError("skipped accounting")
    losses.update({"missing": missed, "skipped": info["saved"]})
    return {
        "assignments_sha256": sha((root / "cells.json").read_bytes()),
        "receipts_sha256": plan["receipts"],
        "fields": len(specs),
        "requested_dates": len(specs) * 3,
        "returned_dates": len(
            {
                int(r[0])
                for f, rs in zip(specs, records, strict=True)
                for r, s in zip([v for seq in f["rows"] for v in seq], rs, strict=True)
                if s
            }
        ),
        "planned_frames": sum(len(rs) for rs in records),
        "requested_frames": sum(len(rs) for rs in records) - info["saved"],
        "stopped_fields": len(info["stopped"]),
        "images": sum(bool(r) for rs in records for r in rs),
        "bytes": sum(r["bytes"] for rs in records for r in rs if r),
        "field_status": plan["status"],
        "losses": losses,
        "sites": len(SITES),
        "planning_draws_per_site": PLAN_N,
        "held_draws_per_field": CHECK_N,
        "total_opportunities": len(specs) * CHECK_N,
        "covered": total,
        # A distinct 4 x 4 arcsecond cell per field, integrated under the common motion prior.
        "effective_square_arcseconds": {key: 16 * total[key] / CHECK_N for key in ARMS},
        "fields_with_visits": details,
        "production_eligible": False,
    }


if __name__ == "__main__":
    os.umask(0o077)
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--freeze", action="store_true")
    args = p.parse_args()
    root = args.root.resolve()
    print(json.dumps(audit(root, *plan(root, args.freeze)), indent=2, sort_keys=True))
