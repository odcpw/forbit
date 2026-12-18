"""Can coincident eclipses retain extra depth after a shared timing error?"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uncertainty"))
import ephemeris
from ephemeris import model

# Degree-five positive rule for two Gaussian timing coordinates.
_ANGLES = np.arange(6) * np.pi / 3
_NODES = 2 * np.vstack(([0, 0], np.column_stack((np.cos(_ANGLES), np.sin(_ANGLES)))))
_WEIGHTS = np.array([6] + [1] * 6) / 12


def _contrast(scene, shape, delta):
    """Profile local lines and residual short timing shifts at each timing node."""
    x = scene.x - delta[scene.idx]
    short, tangent = model._profile(x, scene.exposure, *shape)
    # Local score template for an equal-area mixture. No best-width selection.
    extra = (
        sum(
            model._profile(x, scene.exposure, width, 0.20)[0] / width
            for width in (0.8, 1.0, 1.2)
        )
        / 3
    )
    tangent = scene.detrend(tangent)
    norm = scene.total(tangent**2)

    def project(z):
        value = scene.detrend(z)
        coefficient = scene.total(tangent * value) / np.where(
            norm > 1e-12, norm, np.inf
        )
        return value - tangent * coefficient[scene.idx]

    h, g, y = map(project, (short, extra, scene.y))
    use = (scene.total(h**2) > 0.3) & (scene.total(g**2) > 0.3)
    samples = use[scene.idx]
    take = scene.idx[samples]
    if not len(take):
        return None
    elapsed = (scene.day - scene.day.mean()) / np.ptp(scene.day)
    anchor = scene.anchor[take]
    design = np.column_stack(
        (h[samples], h[samples] * elapsed[take], g[samples] * anchor)
    )
    return design, y[samples], scene.quarter[take], anchor


def _solve(design, y, quarter, anchor, noise):
    """Solve full and delete-one regressions from quarter cross products."""
    labels, group = np.unique(quarter, return_inverse=True)
    if len(labels) < 3:
        return None
    cols = design.T
    cross = np.array([[np.bincount(group, weights=a * b) for b in cols] for a in cols])
    xy = np.column_stack([np.bincount(group, weights=a * y) for a in cols])
    full, rhs = design.T @ design, design.T @ y
    gram = np.vstack((full[None], full - np.moveaxis(cross, -1, 0)))
    if np.max(np.linalg.cond(gram)) > 1e6:
        return None
    # Symmetric normal equations. Only the linear functional for excess is needed.
    target = np.zeros((len(gram), 3, 1))
    target[:, 2, 0] = 1.0
    row = np.linalg.solve(gram, target)[:, :, 0]
    depth = row[0] @ rhs
    deleted = np.sum(row[1:] * (rhs - xy), axis=1)
    u = design @ row[0]
    variance = max(noise**2 * (u @ u), (len(labels) - 1) * np.var(deleted))

    def effective(mask):
        mass = np.bincount(group, weights=u**2 * mask)
        return mass.sum() ** 2 / (mass @ mass) if np.any(mass) else 0.0

    return depth, variance, min(effective(anchor), effective(~anchor)), deleted.min()


def _block(scene, shape, nodes, center, span, noise):
    if len(scene.day) < 3:
        return None
    shifts = nodes @ ephemeris._design(scene.day, center, span).T
    if noise is None or np.max(abs(shifts)) > 0.4:
        return None
    estimates = []
    for shift in shifts:
        data = _contrast(scene, shape, shift)
        if data is None:
            return None
        result = _solve(*data, noise)
        if result is None or not np.isfinite(result).all():
            return None
        estimates.append(result)
    return np.array(estimates).T


def assess(t, depth, q, trial, fit, rivals):
    """A support flag is conditional on the assumed shared timing displacement."""
    skip = {"covered": False, "supported": False}
    if fit["n"] != 2 and not any(
        rivals[name]["hold"] for name in ("coverage", "ephemeris")
    ):
        return skip
    p, h = trial["period"], trial["epoch"]
    width = trial["duration"] * 24 / 24  # Match the submitted hours round trip.
    early = q <= 11
    off = early & (abs(t - h - p * np.rint((t - h) / p)) >= 1.7 * width)

    def scene(use):
        return model.Events(t[use], depth[use], q[use], p, h, width, fit["n"])

    training = scene(early)
    shape = fit["shape"]
    blocks = []
    try:
        clock = ephemeris._clock(
            training, shape, model._noise(t[off], depth[off], q[off])
        )
        if clock is None:
            return skip
        mean, factor, center, span = clock
        # Marginalize the two timing coordinates. Refit both depths at each node.
        root = np.linalg.cholesky(factor[:2] @ factor[:2].T)
        nodes = mean[:2] + _NODES @ root.T
        for events, use in ((training, early), (scene(~early), ~early)):
            noise = model._noise(t[use], depth[use], q[use])
            block = _block(events, shape, nodes, center, span, noise)
            if block is None:
                return skip
            blocks.append(block)
    except np.linalg.LinAlgError:
        return skip
    extra, variance, quarters, deleted = np.stack(blocks, axis=1)
    mu = extra @ _WEIGHTS
    residual = extra - mu[:, None]
    covariance = (residual * _WEIGHTS) @ residual.T + np.diag(variance @ _WEIGHTS)
    error = np.sqrt(np.diag(covariance))
    z = mu / error
    corr = covariance[0, 1] / np.prod(error)
    score = z.sum() / np.sqrt(2 + 2 * max(0.0, corr))
    mismatch = abs(mu[0] - mu[1]) / np.sqrt(np.trace(covariance) - 2 * covariance[0, 1])
    supported = (
        quarters.min() >= 3
        and deleted.min() > 0
        and z.min() >= 1.25
        and score >= 3.5
        and mismatch <= 3
    )
    return {
        "covered": True,
        "supported": bool(supported),
        "early_z": float(z[0]),
        "late_z": float(z[1]),
        "score": float(score),
        "mismatch": float(mismatch),
        "effective_quarters": float(quarters.min()),
        "deletion_positive": bool(deleted.min() > 0),
    }
