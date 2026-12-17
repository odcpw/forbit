"""Does a linear timing error in the short train explain a late extra dip?"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint17"))
import model


class _Scene(model.Events):
    def timing_bound(self, *args):
        # Only extra and sigma are used. Skip the unrelated independent-shift bound.
        return 0.0


def _design(day, center, span):
    return np.column_stack((np.ones(len(day)), (day - center) / span))


def _clock(s, shape, noise):
    """Fit displacements in duration units on early non-anchor events only."""
    if noise is None or (~s.anchor).sum() < 6:
        return None
    day = s.day[~s.anchor]
    center, span = np.mean(day), np.ptp(day)
    design = _design(s.day, center, span)
    b = np.zeros(2)
    for _ in range(12):
        x = s.x - (design @ b)[s.idx]
        profile, tangent = model._profile(x, s.exposure, *shape)
        h, d = s.detrend(profile), s.detrend(-tangent)
        hh = s.total(h * h)
        hd = s.total(h * d)
        amp = s.total(h * s.y) / np.maximum(hh, 1e-12)
        d -= h * (hd / np.maximum(hh, 1e-12))[s.idx]
        dd = s.total(d * d)
        use = ~s.anchor & (hh > 0.3) & (dd > 0.3) & (amp * np.sqrt(hh) > 3 * noise)
        keys, groups = np.unique(s.quarter[use], return_inverse=True)
        if len(keys) < 4 or use.sum() < 6:
            return None
        dy = s.total(d * s.y)[use]
        a = amp[use]
        r = dy / (a * dd[use])
        se = np.maximum(noise / (a * np.sqrt(dd[use])), model._mad(r))
        w = np.minimum(1.0, 2.5 * se / np.maximum(1e-12, abs(r))) / se**2
        X = design[use]
        info = (X.T * w) @ X
        if np.linalg.cond(info) > 1e6:
            return None
        step = np.linalg.solve(info, X.T @ (w * r))
        move = np.max(abs(X @ step))
        if move < 1e-4:
            break
        b += step * min(1.0, 0.1 / move)
        if np.max(abs(X @ b)) > 0.35:
            return None
    else:
        return None

    # Local leave-quarter influence, keeping support and robust weights fixed.
    log_a = np.log(a)
    slope = (dy / a - hd[use]) / hh[use]
    deletes = []
    for k in range(len(keys)):
        keep = groups != k
        Y = X[keep]
        normal = (Y.T * w[keep]) @ Y
        if np.linalg.cond(normal) > 1e6:
            return None
        delta = np.linalg.solve(normal, Y.T @ (w[keep] * r[keep]))
        level = np.median(log_a[keep] + slope[keep] * (Y @ delta))
        deletes.append([*delta, level])
    z = np.array(deletes)
    z -= z.mean(axis=0)
    jack = (1 - 1 / len(z)) * (z.T @ z)

    # Preserve the larger scatter in every direction, in noise-whitened units.
    scale = max(model._mad(log_a), np.median(noise / (a * np.sqrt(hh[use]))))
    floor = np.zeros((3, 3))
    floor[:2, :2] = np.linalg.inv(info)
    floor[2, 2] = np.pi * scale**2 / (2 * len(a))
    root = np.linalg.cholesky(floor)
    inv = np.linalg.inv(root)
    vals, vecs = np.linalg.eigh(inv @ jack @ inv.T)
    factor = root @ ((vecs * np.sqrt(np.maximum(1.0, vals))) @ vecs.T)
    return np.r_[b, np.median(log_a)], factor, center, span


def _nodes():
    """Positive degree-five Gaussian rule in three dimensions."""
    phi = (1 + np.sqrt(5.0)) / 2
    v = np.array([[0, j, k * phi] for j in (-1, 1) for k in (-1, 1)])
    shell = np.vstack([np.roll(v, j, axis=1) for j in range(3)])
    return np.vstack([np.zeros(3), shell * np.sqrt(5 / (1 + phi**2))])


NODES = _nodes()
WEIGHTS = np.array([8] + [1] * 12) / 20


def _improved(s, original, shifted):
    """Compare profiled, positive-depth fits away from late anchor events."""

    def strength(profile):
        h = s.detrend(profile)
        hh = s.total(h * h)
        return hh, s.total(h * s.y) / np.sqrt(np.maximum(1e-12, hh))

    a, base = strength(original)
    b, new = strength(shifted)
    off = ~s.anchor & (a > 0.3) & (b > 0.3)
    if off.sum() < 3 or len(np.unique(s.quarter[off])) < 2:
        return None
    return float(np.mean(new[off] > np.maximum(0.0, base[off])))


def _propagate(s, shape, noise, shifts, amplitudes):
    """Undo short-train leakage only. Keep the extra template and windows fixed."""
    original = model._profile(s.x, s.exposure, *shape)[0]
    y = s.y
    rows = []
    for delta, amplitude in zip(shifts, amplitudes, strict=True):
        shifted = model._profile(s.x - delta[s.idx], s.exposure, *shape)[0]
        if not rows:
            improved = _improved(s, original, shifted)
        s.y = y - amplitude * s.detrend(shifted - original)
        fit = s.fit(shape, noise)
        if fit is None:
            return None
        rows.append((fit["extra"], fit["sigma"]))
    return np.array(rows).T, improved


def assess(t, depth, q, trial, fit):
    """Veto only a resolved clock correction corroborated by late short events."""
    p, h = trial["period"], trial["epoch"]
    width = trial["duration"] * 24 / 24  # Same hours round-trip as the caller.
    n, shape = fit["n"], fit["shape"]
    early = q <= 11
    t0, y0, q0 = t[early], depth[early], q[early]
    training = _Scene(t0, y0, q0, p, h, width, n)
    off = abs(t0 - h - p * np.rint((t0 - h) / p)) >= 1.7 * width
    clock = _clock(training, shape, model._noise(t0[off], y0[off], q0[off]))
    out = {"hold": False, "covered": False}
    if clock is None:
        return out
    mean, factor, center, span = clock
    perturb = NODES @ factor.T
    if np.max(abs(perturb[:, 2])) > np.log(2):
        return out
    nodes = mean + perturb
    amplitudes = np.exp(nodes[:, 2])
    late = ~early
    future = _Scene(t[late], depth[late], q[late], p, h, width, n)
    blocks = []
    for scene, mask in ((training, early), (future, late)):
        design = _design(scene.day, center, span)
        shifts = nodes[:, :2] @ design.T
        if np.max(abs(shifts)) > 0.4:
            return out
        noise = model._noise(t[mask], depth[mask], q[mask])
        result = _propagate(scene, shape, noise, shifts, amplitudes)
        if result is None:
            return out
        block, improved = result
        blocks.append(block)

    # Use common perturbations in both blocks to retain their covariance.
    endpoint = design[-1]
    delay = endpoint @ mean[:2]
    uncertainty = np.linalg.norm(endpoint @ factor[:2])
    extra, sigma = np.stack(blocks, axis=1)
    retained = extra @ WEIGHTS
    centered = extra - retained[:, None]
    timing = (centered * WEIGHTS) @ centered.T
    total = timing + np.diag((sigma**2) @ WEIGHTS)
    errors = np.sqrt(np.diag(total))
    rho = max(0.0, total[0, 1] / np.prod(errors))
    z = retained / errors
    score = z.sum() / np.sqrt(2 + 2 * rho)
    submitted = fit["late"]["extra"]
    sensitivity = np.sqrt(timing[1, 1])
    hold = (
        abs(delay) - 3 * uncertainty > 0.09
        and improved is not None
        and improved >= 2 / 3
        and retained[1] + 2 * sensitivity < submitted / 2
        and z[1] < 1.25
    )
    return {
        "hold": bool(hold),
        "covered": True,
        "delay": float(delay),
        "error": float(uncertainty),
        "improved": improved,
        "late_fraction": float(retained[1] / submitted),
        "late_sensitivity": float(sensitivity / submitted),
        "early_z": float(z[0]),
        "late_z": float(z[1]),
        "score": float(score),
    }
