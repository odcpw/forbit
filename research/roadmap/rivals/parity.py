"""Can alternating eclipse depths predict the apparent additional dip?"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint17"))
import model


def _points(t, y, q, trial, fit):
    """One fitted depth per usable short event, projected off timing errors."""
    n = fit["n"]
    p, epoch, width = (trial[k] for k in ("period", "epoch", "duration"))
    scene = model.Events(t, y, q, p, epoch, width * 24 / 24, n)
    shape, timing = model._profile(scene.x, scene.exposure, *fit["shape"])
    h, tangent = scene.detrend(shape), scene.detrend(timing)
    tt = scene.total(tangent**2)
    beta = scene.total(tangent * h) / np.where(tt > 1e-12, tt, np.inf)
    h -= tangent * beta[scene.idx]
    energy = scene.total(h**2)
    ok = energy > 0.3
    depth = scene.total(h * scene.y)[ok] / energy[ok]
    error = model._noise(t, y, q) / np.sqrt(energy[ok])
    cycles = np.rint(scene.day[ok] / (p / n)).astype(int)
    return cycles, scene.quarter[ok], depth, error


def _difference(j, off, depth, error, parity):
    """Center minus interpolation between nearest off-anchor events of given parity."""
    steps = np.arange(-8 + parity, 9, 2)
    target = j[:, None] + steps
    pos = np.searchsorted(j, target).clip(max=len(j) - 1)
    ok = (j[pos] == target) & off[pos]
    lo = np.max(np.where(ok & (steps < 0), pos, -1), axis=1)
    hi = np.min(np.where(ok & (steps > 0), pos, len(j)), axis=1)
    valid = (lo >= 0) & (hi < len(j))
    # Keep arrays aligned. Only complete brackets enter either statistic.
    lo, hi = lo.clip(min=0), hi.clip(max=len(j) - 1)
    a = (j[hi] - j) / np.where(valid, j[hi] - j[lo], 1)
    contrast = depth - a * depth[lo] - (1 - a) * depth[hi]
    se = np.sqrt(error**2 + (a * error[lo]) ** 2 + ((1 - a) * error[hi]) ** 2)
    return valid, contrast, se


def _measure(t, y, q, trial, fit):
    j, quarter, depth, error = _points(t, y, q, trial, fit)
    if len(j) < 5:
        return None
    off = j % fit["n"] != 0
    sign = 1 - 2 * (j % 2)
    opposite, gap, gap_error = _difference(j, off, depth, error, 1)
    same, residual, residual_error = _difference(j, off, depth, error, 0)

    def medians(mask, *columns):
        values = np.column_stack(columns)
        return np.array(
            [
                np.median(values[mask & (quarter == k)], axis=0)
                for k in np.unique(quarter[mask])
            ]
        )

    control = medians(off & opposite, sign * gap, gap_error)
    anchor = medians(~off & opposite & same, sign * gap, residual, residual_error, sign)
    if len(control) < 3 or len(anchor) < 2:
        return None
    return control, anchor


def _support(x, error):
    scale = max(model._mad(x), np.median(error))
    return float(np.sqrt(len(x)) * np.median(x) / scale)


def assess(t, depth, q, trial, fit):
    """Apply only to a joint extra call. No fit or clock can be changed here."""
    out = {
        "hold": False,
        "identified": fit["n"] != 2,
        "covered": False,
        "repeated": False,
        "residual_support": False,
        "early_z": None,
        "late_z": None,
    }
    if not out["identified"]:
        return out
    blocks = []
    for name, use in (("early_z", q <= 11), ("late_z", q > 11)):
        pair = _measure(t[use], depth[use], q[use], trial, fit)
        if pair is None:
            return out
        control, anchor = pair
        out[name] = _support(*control.T)
        if name == "early_z":
            # Freeze amplitude using only early non-anchor eclipses.
            amplitude = np.median(control[:, 0]) / 2
        blocks.append((control, anchor, out[name]))
    out["covered"] = True
    if amplitude <= 0:
        return out

    out["repeated"] = all(
        z >= 3
        and np.mean(c[:, 0] > amplitude / 2) >= 0.75
        and np.median(a[:, 0]) > amplitude / 2
        and np.mean(a[:, 3] > 0) >= 0.75
        for c, a, z in blocks
    )
    out["residual_support"] = any(
        np.median(a[:, 1]) > amplitude / 2 or _support(a[:, 1], a[:, 2]) >= 2
        for _, a, _ in blocks
    )
    out["hold"] = out["repeated"] and not out["residual_support"]
    return out
