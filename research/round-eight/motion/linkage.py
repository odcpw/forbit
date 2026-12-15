"""Predict a third visit from the first two, without searching the held-out image."""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from astropy.time import Time
from astropy.wcs import WCS

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from gather import arguments, collect, sha
from orbits import context, observer, tracks
from pilot import THRESHOLD, index, search
from reduction import add, choose, reduce_frames

OFFSETS = np.stack(np.mgrid[-4:5, -4:5], axis=-1).reshape(-1, 2) * 0.5
DRAWS = 8
TOL = 1.0
SEED = 81937
GROUPS = ("faint", "bright", "impostor", "lost", "blank")


def projector(center, pos, frames):
    # Each visit has a different pointing, but all trajectories use the same
    # tangent plane. Verify a local polynomial against every native warp WCS.
    tangent = WCS(naxis=2)
    tangent.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    tangent.wcs.radesys = "ICRS"
    tangent.wcs.crpix = [1, 1]
    tangent.wcs.cdelt = [1 / 3600, 1 / 3600]
    tangent.wcs.crval = center
    anchor = np.array(tangent.world_to_pixel_values(*pos))

    def exact(frame, rows):
        sky = tangent.pixel_to_world(*(rows + anchor).T)
        return np.stack(frame[1].world_to_pixel(sky), axis=-1)

    def grid(step):
        return np.stack(np.mgrid[-120:121:step, -120:121:step], axis=-1).reshape(-1, 2)

    def basis(rows):
        x, y = rows.T
        return np.column_stack((np.ones(len(rows)), x, y, x * x, x * y, y * y))

    coeff = np.linalg.lstsq(basis(grid(120)), exact(frames[0], grid(120)), rcond=None)[
        0
    ]
    if np.linalg.norm(coeff[0] - np.array(frames[0][2].shape) / 2) > 3:
        raise ValueError("cutout misplaced")
    valid = grid(48)
    fit = basis(valid) @ coeff
    for f in frames:
        if np.linalg.norm(fit - exact(f, valid), axis=1).max() > 0.001:
            raise ValueError("warp astrometry drift")

    def pixels(points):
        x, y = np.moveaxis(points - anchor, -1, 0)
        a, b, c, d, e, f = coeff
        return np.stack(
            [
                a[i] + x * (b[i] + x * d[i] + y * e[i]) + y * (c[i] + f[i] * y)
                for i in (0, 1)
            ],
            axis=-1,
        )

    return pixels


def visit(field, j, root, records, losses):
    rows = field["rows"][j]
    begin = sum(map(len, field["rows"][:j]))
    pos = field["positions"][j]
    spec = {**field, "center": pos, "dates": [field["dates"][j]], "rows": rows}
    frames = choose(root, spec, records[begin : begin + len(rows)], losses)
    if frames is None:
        return None
    pixels = projector(field["center"], pos, frames)
    reduced = reduce_frames(frames)
    return (frames, pixels, reduced) if reduced is not None else None


def extend(ctx, first, future):
    # Keep the original emission reference, time scale and observer anchor.
    t = Time(first, format="mjd", scale="tai")
    ref = t[0] + (t[-1] - t[0]) / 2
    u = Time(future, format="mjd", scale="tai")
    return ctx[0], (u.tdb - ref.tdb).jd, ctx[2], observer(u)


def grid_state(ctx):
    # Sample the inverse distance and circular velocity direction more finely
    # for long arcs so that orbit spacing is roughly fixed on the detector.
    d = max(float(np.ptp(ctx[1])), 1)
    inv, angle = np.meshgrid(
        np.linspace(1 / 46, 1 / 35, 1 + int(28 * d)),
        np.linspace(-0.35, 0.35, 1 + int(13 * d)),
    )
    n = inv.size
    return 1 / inv.ravel(), angle.ravel(), np.zeros((n, 2)), np.ones(n), np.zeros(n)


def sample(seed, shift, n):
    rng = np.random.default_rng(seed)
    return (
        1 / rng.uniform(1 / 44, 1 / 37, n),
        rng.uniform(-0.25, 0.25, n),
        rng.uniform(-2, 2, (n, 2)) + shift,
        rng.uniform(0.97, 1.03, n),
        rng.uniform(-0.04, 0.04, n),
    )


def swap(ctx, params):
    # Construct a second bound orbit crossing the first at the middle
    # exposure of night two. Its new distance changes its apparent velocity.
    a, b, c, d, e = params
    other = (a * 0.85, b, c.copy(), d, e)
    target = tracks(ctx, *params, truth=True)[:, 4]
    middle = (ctx[0], ctx[1][4:5], ctx[2], ctx[3][4:5])
    for _ in range(3):
        other[2][:] += target - tracks(middle, *other, truth=True)[:, 0]
    if (
        np.linalg.norm(target - tracks(middle, *other, truth=True)[:, 0], axis=1).max()
        > 0.001
    ):
        raise ValueError("impostor alignment failed")
    return other


def geometry(paths, delta, visits):
    ok = []
    indices = []
    for j, (_, pixels, (_, mask, _, _)) in enumerate(visits):
        xy = paths[:, None, 3 * j : 3 * j + 3] + delta[None, :, None, :]
        ids, good = index(pixels(xy).reshape(-1, 3, 2), mask)
        ok.append(good)
        indices.append(ids)
    return np.logical_and.reduce(ok), indices


def cells(ctx, visits):
    states = grid_state(ctx)
    paths = tracks(ctx, *states)
    # Use only first and second visit masks, never future support.
    cells = np.stack(np.mgrid[-5:6, -5:6], axis=-1).reshape(-1, 2) * 8
    support = geometry(paths[::8], cells, visits)[0].reshape(-1, len(cells)).sum(0)
    loc = (
        cells[int(support.argmax())]
        if support.max() > support[len(cells) // 2]
        else np.zeros(2)
    )
    other = np.where(np.linalg.norm(cells - loc, axis=1) >= 48, support, -1)
    shifts = [loc]
    if other.max() > 0:
        shifts.append(cells[other.argmax()])
    return states, paths, shifts


def training(states, paths, loc, visits, diag):
    ids = [[], []]
    keep = []
    batch = 2048
    for begin in range(0, len(paths), batch):
        match, indices = geometry(paths[begin : begin + batch], OFFSETS + loc, visits)
        keep.append(np.flatnonzero(match) + begin * len(OFFSETS))
        for saved, arr in zip(ids, indices, strict=True):
            saved.append(arr[:, match].astype(np.int32))
    valid = np.concatenate(keep)
    diag["proposed"] += len(paths) * len(OFFSETS)
    diag["train_supported"] += len(valid)
    return states, valid, [np.concatenate(q, axis=1) for q in ids], loc


def image(visit, path, times, peak):
    frames, pixels, (residual, mask, weights, scale) = visit
    if path is None:
        return residual / scale[:, None, None]
    buf = np.zeros_like(residual)
    rates = np.gradient(path, times, axis=0)
    uv = pixels(path)
    for j, f in enumerate(frames):
        trail = pixels(path[j] + rates[j] * f[4] / 86400) - uv[j]
        add(buf, j, uv[j], trail, f[3], peak)
    buf *= mask
    buf -= weights * buf.sum(0)
    buf += residual
    buf /= scale[:, None, None]
    return buf


def decide(trained, ctx, visits, path, peak):
    states, valid, indices, loc = trained
    if not valid.size:
        return None
    scores = []
    for j, (visit, idx) in enumerate(zip(visits, indices, strict=True)):
        sl = slice(3 * j, 3 * j + 3)
        values = image(visit, None if path is None else path[sl], ctx[1][sl], peak)
        scores.append(values.ravel()[idx])
    pick = search(np.concatenate(scores))
    if pick is None:
        return None
    row, delta = divmod(int(valid[pick]), len(OFFSETS))
    return (
        tuple(x[row : row + 1] for x in states),
        loc + OFFSETS[delta],
        int(valid[pick]),
    )


def predict(fit, ctx, later):
    state, offset, _ = fit
    early = tracks(ctx, *state)[0] + offset
    orbital = tracks(later, *state)[0] + offset
    dt = ctx[1]
    velocity = (early[-1] - early[0]) / (dt[-1] - dt[0])
    straight = early[0] + (later[1] - dt[0])[:, None] * velocity
    return early, orbital, straight


def covered(visits, path):
    if path is None:
        return True
    return bool(geometry(path[None], np.zeros((1, 2)), visits)[0][0])


def matched(path, truth):
    return np.linalg.norm(path - truth, axis=1).max() <= TOL


def confirm(visit, times, truth, peak, orbit, straight):
    # Exactly one spatial sample per prediction per exposure. No nearby peak search.
    obs = image(visit, truth, times, peak)
    px = visit[1](np.array([orbit, straight]))
    idx, ok = index(px, visit[2][1])
    if not ok.all():
        raise ValueError("cannot score missing pixels")
    scores = np.clip(obs.ravel()[idx], -6, 6).sum(0) / np.sqrt(3)
    return scores >= THRESHOLD


def assess(
    stats, fit, ctx, later, future, training_covered, path, continuation, peak, injected
):
    stats["cases"] += 1
    planted = training_covered and covered([future], continuation)
    stats["input_covered"] += int(planted)
    if fit is None:
        return None
    stats["alerts"] += 1
    early, orbit, line = predict(fit, ctx, later)
    right = injected and matched(early, path)
    if injected:
        stats["train_correct"] += int(right)
    if not (covered([future], orbit) and covered([future], line)):
        stats["prediction_missing"] += 1
        return None
    # Both predictions get tested whenever the pixels exist, irrespective of
    # injection truth. Additional subsets are for evaluation only.
    passes = confirm(future, later[1], continuation, peak, orbit, line)
    stats["tested"] += 1
    stats["comparable"] += int(planted)
    if injected:
        stats["early_correct_comparable"] += int(right and planted)
    stats["forecasts_diverge"] += int(np.linalg.norm(orbit - line, axis=1).max() > TOL)
    paired = {}
    for method, prediction, passed in zip(
        ("orbit", "line"), (orbit, line), passes, strict=True
    ):
        stats[method + "_accepted"] += int(passed)
        stats[method + "_accepted_comparable"] += int(passed and planted)
        if injected:
            if right and planted:
                error = np.linalg.norm(prediction - continuation, axis=1).max()
                stats[method + "_error_sum_mas"] += round(1000 * float(error))
            correct = right and matched(prediction, continuation)
            stats[method + "_well_predicted"] += int(correct)
            stats[method + "_recovered"] += int(correct and passed)
            stats[method + "_wrong"] += int(not correct and passed)
            stats[method + "_recovered_comparable"] += int(
                correct and passed and planted
            )
            paired[method] = int(correct and passed)
        else:
            paired[method] = int(passed)
    return paired if planted else None


def trial(ctx, later, visits, trained, loc, seed, condition, stats, diag):
    first, future = visits[:2], visits[2]
    n = 256 if condition else DRAWS
    physical = sample(seed, loc, n)
    crossing = swap(ctx, physical)
    train = tracks(ctx, *physical, truth=True)
    fake = train.copy()
    fake[:, 3:] = tracks(ctx, *crossing, truth=True)[:, 3:]
    real = tracks(later, *physical, truth=True)
    other = tracks(later, *crossing, truth=True)
    if condition:
        # Supplementary stress set. Condition injection placement on masks only,
        # never on a fitted track, rank, residual or measured brightness.
        both = np.logical_and.reduce(
            [
                geometry(np.concatenate((a, b), axis=1), np.zeros((1, 2)), visits)[0]
                for a, b in ((train, real), (fake, other))
            ]
        )
        diag["mask_pool"] += n
        diag["mask_eligible"] += int(both.sum())
        take = np.flatnonzero(both)[:DRAWS]
        train, fake, real, other = (v[take] for v in (train, fake, real, other))
    else:
        diag["crossings"] += DRAWS
        diag["crossings_separated"] += int(
            (np.linalg.norm(real - other, axis=-1).min(1) > 2 * TOL).sum()
        )
    scenes = [] if condition else [("blank", 0, None, 8)]
    for i in range(len(train)):
        for g, seq, peak in (
            ("bright", train, 8),
            ("faint", train, 5),
            ("impostor", fake, 8),
        ):
            scenes.append((g, i, seq[i], peak))
    frozen = []
    record = []
    for g, i, path, peak in scenes:
        fit = decide(trained, ctx, first, path, peak)
        frozen.append((g, i, path, peak, fit))
        record.append([loc.tolist(), g, i, fit[-1] if fit else None])

    pair = {}
    for g, i, path, peak, fit in frozen:
        seen = covered(first, path)
        cont = None if g == "blank" else other[i] if g == "impostor" else real[i]
        pair[g, i] = assess(
            stats[g],
            fit,
            ctx,
            later,
            future,
            seen,
            path,
            cont,
            peak,
            g in ("faint", "bright"),
        )
        if g == "bright":
            assess(
                stats["lost"], fit, ctx, later, future, seen, path, None, peak, False
            )
    for i in range(len(train)):
        hit, false_link = pair["bright", i], pair["impostor", i]
        if hit is not None and false_link is not None:
            stats["matched"]["cases"] += 1
            for method in ("orbit", "line"):
                stats["matched"][method + "_correct"] += hit[method]
                stats["matched"][method + "_false"] += false_link[method]
                stats["matched"][method + "_clean"] += hit[method] * (
                    1 - false_link[method]
                )
    return record


def measure(field, visits, diag, seed, stress):
    first, future = visits[:2], visits[2]
    times = [f[0] for v in first for f in v[0]]
    ctx = context(times, field["center"])
    later = extend(ctx, times, [f[0] for f in future[0]])
    stats = {g: Counter() for g in GROUPS + ("matched",)}
    states, paths, shifts = cells(ctx, first)
    record = []
    for j, loc in enumerate(shifts):
        trained = training(states, paths, loc, first, diag)
        record.extend(
            trial(ctx, later, visits, trained, loc, seed + j, False, stats, diag)
        )
        trial(ctx, later, visits, trained, loc, seed + j + 1000, True, stress, diag)
    return stats, record


def study(root, specs, fields):
    counts = {g: Counter() for g in GROUPS}
    counts["matched"] = Counter()
    stress = {g: Counter() for g in counts if g != "blank"}
    losses = Counter()
    diag = Counter()
    decisions = []
    by_field = []
    status = Counter()
    for i, (spec, records) in enumerate(zip(specs, fields, strict=True)):
        visits = [visit(spec, j, root, records, losses) for j in (0, 1, 2)]
        if not all(visits[:2]):
            status["missing_early_visit"] += 1
        elif visits[2] is None:
            status["missing_late_visit"] += 1
        else:
            stats, record = measure(spec, visits, diag, SEED + 2 * i, stress)
            decisions.append([i, record])
            status["three_visits"] += 1
            by_field.append(stats)
            for g, details in stats.items():
                counts[g].update(details)
        print("Processed", i + 1, "fields", file=sys.stderr, flush=True)
    return {
        "totals": counts,
        "mask_stress": stress,
        "fields_status": status,
        "usable_fields": by_field,
        "frame_losses": losses,
        "geometry": diag,
        "training_decisions_sha256": sha(json.dumps(decisions).encode()),
    }


def replay(base, earlier, root):
    specs, fields = collect(base, earlier, root)
    dates = {d for spec in specs for d in spec["dates"]}
    if len(dates) != len(specs) * 3:
        raise ValueError("night reused")
    stats = study(root, specs, fields)
    return dict(
        stats,
        receipts_sha256=sha((root / "receipts.json").read_bytes()),
        nights=len(dates),
        attempted_fields=len(specs),
        requested_images=sum(len(f) for f in fields),
        images=sum(bool(v) for f in fields for v in f),
        bytes=sum(v["bytes"] for f in fields for v in f if v),
        blind_blocks=0,
        production_eligible=False,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            replay(**vars(arguments())), indent=2, sort_keys=True, allow_nan=False
        )
    )
