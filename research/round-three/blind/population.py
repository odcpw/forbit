"""Transparent challenge simulator. Only the generator and post-reveal scorer see truth."""

import numpy as np
from astropy.io import fits
from estimator import D, phase

KINDS = ("natural_single", "natural_pair", "gap_single", "gap_pair")


def extract(path):
    with fits.open(path, memmap=False) as doc:
        a = doc[1].data
        t = a["DATEJD"].astype(float)
        y = a["WHITEFLUX"].astype(float)
        good = (a["STATUS"] == 0) & np.isfinite(t + y) & (y > 0)
    # Bin only three consecutive native exposures on the spacecraft clock.
    if len(t) < 900 or not np.all(np.isfinite(t)):
        return None
    dt = np.diff(t)
    ticks = np.r_[0, np.cumsum(np.rint(dt / (D / 3)).astype(int))]
    ok = good
    k = np.flatnonzero(ok & (ticks % 3 == 0))
    k = k[k + 2 < len(t)]
    ii = k[:, None] + np.arange(3)
    valid = np.all(ok[ii] & (ticks[ii] == ticks[k, None] + np.arange(3)), axis=1)
    valid &= np.all(np.abs(np.diff(t[ii], axis=1) - D / 3) < 0.01 * D, axis=1)
    ii = ii[valid]
    if len(ii) < 1200:
        return None
    tx = t[ii].mean(axis=1)
    if np.any(np.diff(tx) < 0.95 * D) or np.ptp(tx) < 75:
        return None
    z = y[ii].mean(axis=1)
    return tx - t[0] - D / 3, z / np.median(z) - 1


def trapezoid(t, clock, delta, ingress):
    p, e, w = clock
    # Event-time uncertainty is fixed within each simulated period train.
    x = phase(t, p, e) - delta
    dist = abs(x[:, None] + np.linspace(-0.475, 0.475, 20) * D)
    return np.clip((w / 2 - dist) / (w * ingress), 0, 1).mean(axis=1)


def scenes(seed, t, y):
    rng = np.random.default_rng(seed)
    for stress in (False, True):
        if not stress:
            p = rng.uniform(1.4, 4.8)
            q = p * rng.uniform(1.32, 2.45)
            h, e = rng.uniform(0, p), rng.uniform(0, q)
            v, w = rng.uniform(3, 7, 2) * D
            use = np.ones(len(t), bool)
        else:
            # Repeat the adverse missing-data geometry under fresh telescope noise.
            p = int(rng.integers(105, 161)) * D
            q = 2 * p
            e = int(rng.integers(10, 190)) * D
            h = e + 8 * D
            w, v = 1.56 * D, 4.072 * D
            offset = phase(t, q, e) / D
            use = (abs(offset) > 8.15) | np.isin(np.rint(offset), [-3, -2, 4, 5, 8])
        first = (p, h, w)
        second = (q, e, v)
        one = trapezoid(t, first, rng.uniform(-0.9, 0.9) * D, rng.uniform(0.08, 0.27))
        two = trapezoid(
            t, second, rng.uniform(-0.25, 0.25) * D, rng.uniform(0.06, 0.19)
        )
        primary = rng.uniform(0.009, 0.035)
        secondary = rng.uniform(0.002, 0.009)
        base = y - primary * one
        for plant in (False, True):
            obs = base - secondary * two if plant else base
            yield (
                KINDS[2 * int(stress) + int(plant)],
                dict(
                    t=t[use], y=obs[use], first=np.array(first), second=np.array(second)
                ),
            )
