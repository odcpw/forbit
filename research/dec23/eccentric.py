"""Projected eccentric eclipses and a test of source attribution under uncertainty."""

import itertools
import numpy as np
from scipy.stats import t as student
from inputs import fields, exposure, require
import trial
from trial import joint, old, c

N = 160
TAU = 2 * np.pi


def plan(seed):
    cells = list(
        itertools.product(
            ["target", "target", "neighbor", "null"], [True, False], ["alias", "random"]
        )
    )
    return [
        cells[i]
        for i in c.base.rng(seed, 0, "eccentric-plan").permutation(
            np.tile(np.arange(len(cells)), N // len(cells))
        )
    ]


def system(seed, i, cell):
    label = trial.design(seed, i, cell)
    g = c.base.rng(seed, i, "orbit")
    p = label["period"]
    q = (
        p * g.choice([0.5, 1.0, 2.0]) * g.uniform(0.99, 1.01)
        if cell[2] == "alias"
        else np.exp(g.uniform(np.log(1.4), np.log(6)))
    )
    # Solar radii, 1.4 solar masses combined. Avoid contact even at pericentre.
    a = 4.2083 * 1.4 ** (1 / 3) * q ** (2 / 3)
    radius = g.uniform(0.26, 0.78)
    ecc = g.uniform(0.05, min(0.75, 1 - 1.4 * (1 + radius) / a))
    omega = g.uniform(-np.pi, np.pi)
    r0 = a * (1 - ecc**2) / (1 + ecc * np.sin(omega))
    cosi = g.uniform(0, 0.95) * (1 + radius) / r0
    return label, (
        q,
        g.uniform(0, q),
        a,
        radius,
        ecc,
        omega,
        cosi,
        g.uniform(0.12, 0.85),
    )


def mean(f, e):
    u = np.arctan2(np.sqrt(1 - e**2) * np.sin(f), e + np.cos(f))
    return u - e * np.sin(u)


def overlap(d, k):
    z = np.clip(d, 1 - k, 1 + k)
    u = (z * z + 1 - k * k) / (2 * z)
    v = (z - u) / k
    return (
        np.arccos(np.clip(u, -1, 1))
        + k * k * np.arccos(np.clip(v, -1, 1))
        - z * np.sqrt(np.maximum(0, 1 - u * u))
    ) / np.pi


def binary(t, dt, pars):
    q, zero, a, k, e, w, cosi, brightness = pars
    tt = t[:, None] + (np.arange(7) - 3) * dt / 7
    m = (mean(np.pi / 2 - w, e) + TAU * (tt - zero) / q + np.pi) % TAU - np.pi
    u = m.copy()
    for _ in range(11):
        u -= (u - e * np.sin(u) - m) / (1 - e * np.cos(u))
    require(np.max(abs(u - e * np.sin(u) - m)) < 1e-10, "orbit")
    x = a * (np.cos(u) - e)
    y = a * np.sqrt(1 - e**2) * np.sin(u)
    X = x * np.cos(w) - y * np.sin(w)
    Y = x * np.sin(w) + y * np.cos(w)
    blocked = overlap(np.hypot(X, Y * cosi), k) * np.where(Y > 0, 1, brightness)
    return blocked.mean(axis=1) / (1 + brightness * k * k)


def robust(t, x, error, xy, p, w, epoch):
    """Withhold a claim unless multiple observed events favour the same source."""
    if epoch is None:
        return None
    k = np.rint((t - epoch) / p)
    phase = (t - epoch - k * p) / w
    masks = []
    for j in np.unique(k):
        a = k == j
        core = a & (abs(phase) < 0.5)
        left = a & (phase < -0.8) & (phase > -1.8)
        right = a & (phase > 0.8) & (phase < 1.8)
        if min(core.sum(), left.sum(), right.sum()) >= 2:
            masks.append(
                0.5 * (left / left.sum() + right / right.sum()) - core / core.sum()
            )
    n = len(masks)
    if n < 3:
        return None
    masks = np.array(masks)
    depths = masks @ x.reshape(len(t), -1)
    noise = np.median(error, axis=0).ravel()
    for sigma in [0.68, 0.74, 0.82]:
        try:
            _, uv = old.spatial(fields.PIXELS, xy, noise, sigma)
        except ValueError:
            return None
        delta = uv[:, 0] - uv[:, 1]
        margin = depths @ delta
        floor = np.linalg.norm(masks) * np.linalg.norm(delta * noise) / n
        uncertainty = max(floor, margin.std(ddof=1) / np.sqrt(n))
        if margin.mean() <= student.ppf(0.95, n - 1) * uncertainty:
            return None
    return epoch


def forecast(t, x, error, xy, p, w):
    baseline = joint.predict(t, x, error, xy, p, w)["joint"]
    return [baseline, robust(t, x, error, xy, p, w, baseline)]


def predict(job):
    seed, i, key, cell = job
    t, y, err, dt, sector = exposure(key)
    xy, flux = fields.scene(np.median(y, axis=0), np.median(err, axis=0))
    label, pars = system(seed, i, cell)
    p, w = label["period"], label["width"]
    loss = np.zeros((len(t), 2))
    loss[:, 1] = binary(t, dt, pars)
    if label["kind"] != "null":
        loss[:, int(label["kind"] == "neighbor")] += label["depth"] * c.base.eclipse(
            t, p, label["epoch"], w, label["ingress"], dt
        )
    results = []
    for pos, light in [(xy, flux), trial.split(xy, flux, label)]:
        x = y - (loss @ light.T).reshape(y.shape)
        results.append(forecast(t, x, err, pos, p, w))
    return label["id"], sector, results


def check():
    pars = [2.0, 0.0, 7.0, 0.5, 0.0, 0.2, 0.0, 0.4]
    x = binary(np.array([0.0, 0.5, 1.0]), 0.0, pars)
    np.testing.assert_allclose(x, np.array([0.25, 0, 0.1]) / 1.1, atol=1e-7)
    for w in [-1.0, 0.3, 1.7]:
        pars[4:6] = 0.59, w
        phase = (mean(1.5 * np.pi - w, 0.59) - mean(0.5 * np.pi - w, 0.59)) % TAU / TAU
        require(abs(phase - 0.5) > 0.01, "secondary phase")
        np.testing.assert_allclose(
            binary(np.array([0.0, phase * 2]), 0.0, pars), x[[0, 2]], atol=1e-7
        )
