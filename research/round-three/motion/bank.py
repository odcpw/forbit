"""Four matched-budget image searches. Both take the same observations as inputs."""

from functools import lru_cache
import numpy as np
from scipy.ndimage import map_coordinates
from geometry import MU, D, basis, site, angles, tangent

# Reuse the timestamp pattern of the four March 5 exposures at each mock date.
HOURS = (
    np.array([0.7973264, 0.8580324, 0.9069792, 0.9088542]) + 15 / 86400 - 0.85
) * 24
HALF = 44
SLOW = 8
i, j = np.mgrid[-HALF : HALF + 1, -HALF : HALF + 1]
LATTICE = np.stack([i.ravel(), j.ravel()], axis=-1)
BUDGET = 1681
ARMS = ("circle", "east", "ensemble", "physics")


@lru_cache(maxsize=200)
def tile_cache(arm, angle, ticks):
    theta = np.deg2rad(10 * angle)
    axis = np.array([np.cos(theta), np.sin(theta)])
    stretch = ticks / 2
    u = LATTICE @ axis
    v = LATTICE @ np.array([-axis[1], axis[0]])
    order = np.argsort((u / stretch) ** 2 + v * v, kind="stable")[:BUDGET]
    return LATTICE[order].T


@lru_cache(maxsize=12)
def observer(t):
    jd = np.r_[t + 3, t + 3 - 1 / 1440, t + 3 + 1 / 1440, t + HOURS / 24]
    v = site(jd)
    return v[0], (v[2] - v[1]) * 720, v[3:]


def prediction(t, xy, motion, op):
    pos, speed, future = observer(t)
    m = basis(*xy)
    direction = motion @ m[1:] * 24 / D
    slow = np.linalg.norm(motion) <= SLOW
    if op == "fixed":
        distance, rate = np.array([24.0 if slow else 1.65]), np.zeros(1)
    elif op == "jacobian":
        ref, sigma, ds = (24.0, 4.0, 0.001) if slow else (1.65, 0.45, 0.003)
        distance = ref + sigma * np.array([0.0, 1.0, -1.0, 0.0, 0.0])
        rate = ds * np.array([0.0, 0.0, 0.0, 1.0, -1.0])
    elif op == "bank":
        radii = np.linspace(12, 50, 39) if slow else np.linspace(0.85, 3.35, 51)
        radial = (
            np.linspace(-0.004, 0.004, 11) if slow else np.linspace(-0.009, 0.009, 19)
        )
        distance, rate = [v.ravel() for v in np.meshgrid(radii, radial)]
    else:
        raise ValueError(op)
    x = pos + distance[:, None] * m[0]
    v = speed + distance[:, None] * direction + rate[:, None] * m[0]
    if op == "bank":
        r = np.linalg.norm(x, axis=1)
        energy = (v * v).sum(1) / 2 - MU / r
        p = (np.cross(x, v) ** 2).sum(1) / MU
        eccsq = np.maximum(0.0, 1 + 2 * energy * p / MU)
        cosi = np.cross(x, v) @ np.array([0.0, -0.3977772, 0.9174821]) / np.sqrt(p * MU)
        good = (energy < 0) & (p / (1 + np.sqrt(eccsq)) > 0.3)
        if not good.any():
            return np.array([1.0, 0.0]), 1.0
        weights = np.exp(
            -0.5 * (eccsq[good] / 0.17**2 + 2 * (1 - cosi[good]) / 0.22**2)
        )
        x, v = x[good], v[good]
    tt = (HOURS / 24 - 3)[None, :, None]
    mid = x[:, None, :] + tt * v[:, None, :] / 2
    acc = -MU * mid / np.linalg.norm(mid, axis=2, keepdims=True) ** 3
    path = x[:, None, :] + tt * v[:, None, :] + 0.5 * tt**2 * acc - future
    coords = angles(path)
    loc = tangent(coords, xy)
    loc[..., 0] = (
        ((coords[..., 0] - xy[0] + 180) % 360 - 180) * 3600 * np.cos(np.deg2rad(xy[1]))
    )
    if op == "fixed":
        return loc[0]
    if op == "jacobian":
        # One range and one radial-rate secant, scaled to one assumed spread.
        drift = loc.mean(axis=1)
        J = (drift[[1, 3]] - drift[[2, 4]]) * 0.5
        cov = J.T @ J + np.eye(2) * (0.08 * 72) ** 2
        return loc[0], summarize(cov)
    # Differences in plausible trajectories guide search anisotropy.
    # Keep the same fiducial location in every arm, even on a biased prior.
    offsets = loc.mean(axis=1)
    offsets -= np.average(offsets, axis=0, weights=weights)
    cov = (
        offsets.T @ (offsets * weights[:, None]) / weights.sum()
        + np.eye(2) * (0.08 * 72) ** 2
    )
    return summarize(cov)


def summarize(cov):
    eig, rot = np.linalg.eigh(cov)
    return rot[:, 1], min(3.0, np.sqrt(eig[1] / eig[0]))


def search(cube, meta, op):
    xy = np.array(meta["xy"])
    mu = np.array(meta["mu"])
    if op == "physics":
        path, (axis, stretch) = prediction(meta["jd"], xy, mu, "jacobian")
    else:
        path = prediction(meta["jd"], xy, mu, "fixed")
        if op == "ensemble":
            axis, stretch = prediction(meta["jd"], xy, mu, "bank")
        else:
            axis, stretch = np.array([1.0, 0.0]), 1.0 if op == "circle" else 3.0
    path -= np.array(meta["base"])
    orientation = int(np.rint(np.rad2deg(np.arctan2(axis[1], axis[0])) / 10)) % 18
    dx, dy = tile_cache(op, orientation, int(np.rint(stretch * 2)))
    series = np.array(
        [
            map_coordinates(frame, [dy + y + HALF, dx + x + HALF], order=1, cval=np.nan)
            for frame, (x, y) in zip(cube, path, strict=True)
        ]
    )
    valid = np.all(np.isfinite(series), axis=0)
    out = dict(valid=int(valid.sum()), accept=False, score=None, offset=None)
    if not valid.any():
        return out
    power = np.where(valid, np.clip(series, -6.0, 6.0).sum(0) / 2, -np.inf)
    best = np.argmax(power)
    score = power[best]
    out.update(
        score=round(float(score), 5),
        offset=[int(dx[best]), int(dy[best])],
        accept=bool(score >= 5.5 and np.count_nonzero(series[:, best] > 1.8) >= 3),
    )
    return out
