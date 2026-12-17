"""How much extra eclipse depth survives a missing quarter or roll season?"""

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint17"))
import model


def _profile(t, depth, q, trial, fit):
    """Freeze the joint17 weights and drift knots. Refit coefficients on subsets."""
    scene = model.Events(
        t,
        depth,
        q,
        trial["period"],
        trial["epoch"],
        trial["duration"] * 24 / 24,
        fit["n"],
    )
    short, timing = model._profile(scene.x, scene.exposure, *fit["shape"])
    extra, _ = model._profile(scene.x, scene.exposure, 1.0, 0.20)
    tangent = scene.detrend(timing)
    tt = scene.total(tangent**2)

    def remove(x):
        z = scene.detrend(x)
        b = scene.total(z * tangent) / np.where(tt > 1e-12, tt, np.inf)
        return z - tangent * b[scene.idx]

    h, g, y = map(remove, (short, extra, scene.y))
    hh, gg, hg, hy, gy = (scene.total(z) for z in (h * h, g * g, h * g, h * y, g * y))
    ok = (hh > 0.3) & (gg > 0.3)
    gg, hg, gy = (z * scene.anchor for z in (gg, hg, gy))
    anchors, others = ok & scene.anchor, ok & ~scene.anchor
    noise = model._noise(t, depth, q)
    weights = np.zeros_like(hh)
    for use in (anchors, others):
        z = hy[use] / hh[use]
        scale = max(noise, model._mad(z) * np.sqrt(np.median(hh[use])))
        distance = np.abs(z - np.median(z)) * np.sqrt(hh[use]) / scale
        weights[use] = np.minimum(1.0, 2.5 / np.maximum(distance, 1e-12)) / scale**2
    span = np.ptp(scene.day)
    segments = min(int(span / 90), int(others.sum() // 3))
    x = segments * (scene.day - scene.day.min()) / span
    basis = np.maximum(0, 1 - np.abs(x[:, None] - np.arange(segments + 1)))
    quarter = scene.quarter.astype(int)

    def fit_subset(keep):
        # Match the minimum event counts and distinct quarters of the joint fit.
        for mask, required in ((anchors, 2), (others, 3)):
            take = keep & mask
            if take.sum() < required or np.unique(quarter[take]).size < 2:
                return None
        w = weights * keep
        inv = np.linalg.pinv((basis.T * (w * hh)) @ basis, rcond=1e-10, hermitian=True)
        rho = basis @ (inv @ (basis.T @ (w * hg)))
        energy = w @ gg
        info = energy - w @ (rho * hg)
        if info <= 1e-8 * energy:
            return None
        return float(info), float(w @ (gy - rho * hy) / info)

    return fit_subset, quarter, ok


def _deletions(t, y, q, trial, fit, block):
    refit, quarter, ok = _profile(t, y, q, trial, fit)
    info, full = refit(ok)
    baseline = fit[block]
    if not np.allclose(
        (info, full), (baseline["information"], baseline["extra"]), rtol=2e-6, atol=0
    ):
        raise ValueError("coverage contrast differs from submitted joint fit")
    sigma = baseline["sigma"]
    z = full / sigma
    # Q0 was the commissioning interval at the Q1 orientation.
    season = (np.maximum(quarter, 1) - 2) % 4
    result = {}
    for kind, labels in (("quarter", quarter), ("season", season)):
        group = result[kind] = {}
        for label in np.unique(labels[ok]):
            reduced = refit(ok & (labels != label))
            if reduced is None:
                continue
            information, remaining = reduced
            r = information / info
            if not 0.5 <= r < 1 - 1e-8:
                continue
            # Under the working Gaussian model, expected support after
            # deletion is sqrt(r) * z, conditional on the full score.
            expected = math.sqrt(r) * z
            sd = math.sqrt(1 - r)
            support = math.sqrt(r) * remaining / sigma
            influence = (expected - support) / sd
            cutoff = max(1.0, 0.5 * expected / sd, (expected - 1.25) / sd)
            group[int(label)] = (influence, cutoff, r, remaining / full, support)
    return result


def _tail(x):
    return math.erfc(x / math.sqrt(2)) / 2


def _record(label, stats):
    shift, cutoff, info, fraction, support = stats
    return {
        "id": label,
        "shift": round(shift, 5),
        "cutoff": round(cutoff, 5),
        "information_fraction": round(info, 5),
        "depth_fraction": round(fraction, 5),
        "support": round(support, 5),
    }


def assess(t, depth, q, trial, fit):
    """Only inspect accepted extra calls. Never move an eclipse or change its fit."""
    early, late = (
        _deletions(t[m], depth[m], q[m], trial, fit, name)
        for name, m in (("early", q <= 11), ("late", q > 11))
    )
    quarters = {**early["quarter"], **late["quarter"]}
    seasons = sorted(early["season"].keys() & late["season"].keys())
    bound = sum(_tail(v[1]) for v in quarters.values())
    best_quarter = best_season = None
    quarter_margin = season_margin = -math.inf
    for label, v in quarters.items():
        margin = v[0] - v[1]
        if margin > quarter_margin:
            quarter_margin = margin
            best_quarter = _record(label, v)
    for label in seasons:
        a, b = early["season"][label], late["season"][label]
        # Both blocks must show the same influential roll orientation.
        # At least one must also lose half its depth and its support.
        margin = min(a[0] - 1, b[0] - 1, max(a[0] - a[1], b[0] - b[1]))
        if margin > season_margin:
            season_margin = margin
            best_season = {"early": _record(label, a), "late": _record(label, b)}
        pa, pb = _tail(a[1]), _tail(b[1])
        bound += _tail(1) * (pa + pb) - pa * pb
    return {
        "hold": max(quarter_margin, season_margin) >= 0,
        "quarter_hold": quarter_margin >= 0,
        "season_hold": season_margin >= 0,
        "quarter_tests": len(quarters),
        "season_tests": len(seasons),
        "quarter": best_quarter,
        "season": best_season,
        # Round upward to avoid false precision or a zero from erfc underflow.
        "gaussian_union_bound": (
            max(1, math.ceil(min(1.0, bound) * 1000000)) / 1000000
            if quarters or seasons
            else None
        ),
    }
