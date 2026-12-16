"""Three-night recovery, with a matched point estimate and false-continuation controls."""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import gather, read, save, sha
from posterior import MIN_ESS, centers, cloud, votes

# isort: split
from coverage_map import SITES, choose_sites, timing
from linkage import (
    DRAWS,
    GROUPS,
    OFFSETS,
    covered,
    grid_state,
    image,
    matched,
    predict,
    sample,
    search,
    swap,
    tracks,
    training,
    visit,
)

ARMS = ("grid", "mean", "marginal")
SEED = 10519


def prepare(root, freeze):
    fields, records = gather(root)
    extra, extra_records = gather(root, wide=True)
    fields.extend(extra)
    records.extend(extra_records)
    hashes = [r["sha256"] for field in records for r in field if r]
    if len(hashes) != len(set(hashes)):
        raise ValueError("duplicate supplemented products")
    plan = choose_sites(root, fields, records)
    plan["wide_receipts"] = sha((root / "wide-receipts.json").read_bytes())
    path = root / "cells.json"
    if freeze and not path.exists():
        save(path, plan)
    if read(path) != plan:
        raise ValueError("different sampling mask")
    return fields, records, plan


def forecast(trained, ctx, later, visits, path, peak, **integration):
    """Shared nomination, point extrapolation, then the orbit distribution."""
    states, valid, indices, loc = trained
    if not valid.size:
        return None
    images = []
    stamps = []
    for j, (v, idx) in enumerate(zip(visits, indices, strict=True)):
        sl = slice(3 * j, 3 * j + 3)
        observed = image(v, None if path is None else path[sl], ctx[1][sl], peak)
        images.append(observed)
        stamps.append(observed.ravel()[idx])
    pick = search(np.concatenate(stamps))
    if pick is None:
        return None
    h = int(valid[pick])
    row, delta = divmod(h, len(OFFSETS))
    fit = (tuple(x[row : row + 1] for x in states), loc + OFFSETS[delta], h)
    early, orbit, _ = predict(fit, ctx, later)
    observed, errors = map(
        np.concatenate,
        zip(
            *(
                centers(v[1], early[3 * j : 3 * j + 3], images[j], v[2][1], v[0])
                for j, v in enumerate(visits)
            ),
            strict=True,
        ),
    )
    draws = cloud(ctx, later, loc, fit, observed, errors, **integration)
    return h, early, orbit, draws


def score(visits, later, path, future, peak, fit, positive):
    # All votes are cast before computing coverage and accuracy against truth.
    if fit is None:
        outcome = (None,) * 3
    else:
        _, early, orbit, draws = fit
        flux = image(visits[2], future, later[1], peak)
        outcome = votes(visits[2], flux, orbit, draws)
    visible = covered(visits[:2], path) and covered(visits[2:], future)
    counts = Counter(cases=1, covered=int(visible), alerts=int(fit is not None))
    if fit is not None and (draws is None or 1 / (draws[0] @ draws[0]) < MIN_ESS):
        counts["unstable"] += 1
    if positive and visible and outcome[2] is not None:
        # Evaluate uncertainty in the *original* forecast even if the flux test failed.
        prob, _, mu, paths = draws
        radii = np.linalg.norm(paths - mu, axis=2).max(1)
        order = radii.argsort()
        radius = radii[order[np.searchsorted(np.cumsum(prob[order]), 0.9)]]
        err = np.linalg.norm(mu - future, axis=1).max()
        counts["radius_trials"] += 1
        counts["inside_90"] += int(err <= radius)
        counts["radius_sum_mas"] += round(1000 * float(radius))
    calls = []
    for i, (arm, vote) in enumerate(zip(ARMS, outcome, strict=True)):
        counts[arm + "_tested"] += int(vote is not None)
        counts[arm + "_accepted"] += int(bool(vote))
        if not positive:
            calls.append(bool(vote))
            continue
        right = False
        if vote is not None:
            a, b = (early, orbit) if i == 0 else (draws[1], draws[2])
            right = matched(a, path) and matched(b, future)
            counts[arm + "_on_target"] += int(right and visible)
            counts[arm + "_wrong"] += int(bool(vote) and not right)
        calls.append(bool(vote) and right and visible)
        counts[arm + "_recovered"] += int(calls[-1])
    return counts, outcome, calls


def run(field, visits, loc, seed, diag, **integration):
    ctx, later = timing(visits[:2], visits[2], field["center"])
    states = grid_state(ctx)
    trained = training(states, tracks(ctx, *states), loc, visits[:2], diag)
    plant = sample(seed, loc, DRAWS)
    false = swap(ctx, plant)
    t = tracks(ctx, *plant, truth=True)
    u = tracks(later, *plant, truth=True)
    mix = t.copy()
    mix[:, 3:] = tracks(ctx, *false, truth=True)[:, 3:]
    displaced = tracks(later, *false, truth=True)
    scene = [("blank", 0, None, None, 8)]
    for j in range(DRAWS):
        scene.extend(
            [
                ("bright", j, t[j], u[j], 8),
                ("faint", j, t[j], u[j], 5),
                ("impostor", j, mix[j], displaced[j], 8),
            ]
        )
    # Complete the entire bank of forecasts for this field before evaluating
    # third-night flux. Reuse bright forecasts unchanged on disappearance.
    fits = []
    for group, j, a, b, peak in scene:
        found = forecast(trained, ctx, later, visits[:2], a, peak, **integration)
        fits.append((group, j, a, b, peak, found))
        if group == "bright":
            fits.append(("lost", j, a, None, peak, found))
    totals = {g: Counter() for g in GROUPS}
    ledger = []
    calls = {}
    for group, j, a, b, peak, found in fits:
        stat, decision, calls[group, j] = score(
            visits, later, a, b, peak, found, group in ("bright", "faint")
        )
        totals[group].update(stat)
        ledger.append([group, j, found[0] if found else None, decision])
    for j in range(DRAWS):
        for arm, yes, crossed, missing in zip(
            ARMS,
            calls["bright", j],
            calls["impostor", j],
            calls["lost", j],
            strict=True,
        ):
            totals["bright"][arm + "_clean"] += int(yes and not crossed and not missing)
    for g in ("bright", "faint"):
        for j in range(DRAWS):
            x, y, z = calls[g, j]
            totals[g]["gain_over_grid"] += int(z and not x)
            totals[g]["loss_to_grid"] += int(x and not z)
            totals[g]["gain_over_mean"] += int(z and not y)
            totals[g]["loss_to_mean"] += int(y and not z)
    return totals, ledger


def study(root, fields, records, plan):
    total = {g: Counter() for g in GROUPS}
    reports = []
    auth = []
    budget = Counter()
    for i, (field, recs, assignment) in enumerate(
        zip(fields, records, plan["assignments"], strict=True)
    ):
        if assignment is None:
            continue
        visits = [visit(field, j, root, recs, Counter()) for j in range(3)]
        if not all(visits):
            raise ValueError("reduction lost an assigned field")
        loc = SITES[assignment["cells"][2]]
        result, ledger = run(field, visits, loc, SEED + i, budget)
        reports.append(result)
        auth.append([i, ledger])
        for key, counter in total.items():
            counter.update(result[key])
        print("Processed field", len(reports), file=sys.stderr, flush=True)
    if len({d for f in fields for d in f["dates"]}) != 3 * len(fields):
        raise ValueError("reused date")
    return {
        "fields": len(fields),
        "status": plan["status"],
        "draws_per_field": DRAWS,
        "images": sum(bool(x) for f in records for x in f),
        "bytes": sum(x["bytes"] for f in records for x in f if x),
        "planned_images": sum(len(f) for f in records),
        "losses_including_skips": plan["loss"],
        "receipts": plan["receipts"],
        "wide_receipts": plan["wide_receipts"],
        "cells": sha((root / "cells.json").read_bytes()),
        "votes": sha(json.dumps(auth).encode()),
        "training": budget,
        "totals": total,
        "by_field": reports,
        "production_eligible": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--freeze", action="store_true")
    args = parser.parse_args()
    root = args.root.resolve()
    data = prepare(root, args.freeze)
    if args.freeze:
        print(data[-1]["status"])
    else:
        print(json.dumps(study(root, *data), indent=2, sort_keys=True, allow_nan=False))
