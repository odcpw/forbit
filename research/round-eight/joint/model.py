"""Collapsed finite-template comparison. No injection keys, calibration data or catalogues."""

import itertools

import numpy as np
from scipy.special import logsumexp

DT = 1765.46 / 86400
RIDGE = 1 / 32**2
GRID = np.array(
    list(itertools.product((-1.0, 0.0, 1.0), (-1.0, 0.0, 1.0), (0.86, 1.16, 1.46)))
)


def bank(t, peak):
    """Use middle epochs so period perturbations do not walk the central event."""
    p, h, w = peak
    span = np.ptp(t)
    center = h + p * round(((t[0] + t[-1]) / 2 - h) / p)
    return np.column_stack(
        [
            p * (1 + 1.25 * DT * GRID[:, 0] / span),
            center + 0.55 * DT * GRID[:, 1],
            w * GRID[:, 2],
        ]
    )


def profile(t, clocks):
    """Analytic cadence average of a trapezoid with fractional ingress 0.18."""
    p, h, w = clocks.T[:, :, None]
    d = t - h
    x = np.abs(d - p * np.rint(d / p))
    ramp = 0.18 * w

    def primitive(u):
        z = (w / 2 - np.abs(u)).clip(min=0)
        return np.sign(u) * (
            w / 2 - ramp / 2 - np.where(z > ramp, z - ramp / 2, z * z / (2 * ramp))
        )

    return (primitive(x + DT / 2) - primitive(x - DT / 2)) / DT


def contrasts(t, rows):
    """Whiten irregular AR noise and remove a constant and slope per 1.5-day block."""
    starts = np.r_[0, np.flatnonzero(np.diff(np.floor(t / 1.5))) + 1]
    rho = np.r_[0.0, np.exp(-np.diff(t) / 0.03)]
    rho[starts] = 0.0
    weight = 1 / np.sqrt(1 - rho * rho)

    def whiten(a):
        return (a - np.roll(a, 1, axis=-1) * rho) * weight

    def sums(a):
        return np.add.reduceat(a, starts, axis=-1)

    labels = np.repeat(np.arange(len(starts)), np.diff(np.r_[starts, len(t)]))
    u = whiten(np.ones(len(t)))
    u /= np.sqrt(sums(u * u))[labels]
    v = whiten(t % 1.5)
    v -= u * sums(u * v)[labels]
    norm = np.sqrt(sums(v * v))
    rank = len(starts) + int((norm > 1.0e-8).sum())
    v /= np.where(norm > 1.0e-8, norm, np.inf)[labels]
    x = whiten(rows)
    # The Gram matrix of the projected contrasts, without an n-by-n matrix.
    a = sums(x * u)
    b = sums(x * v)
    return x @ x.T - a @ a.T - b @ b.T, len(t) - rank


def evidence(gram, n):
    """Null-relative log marginal likelihood of every one- and two-column model."""
    d = np.diag(gram)[1:] + RIDGE
    c = gram[1:, 0]
    residual = gram[0, 0] + 2e-6
    scale = 2 + n / 2
    single = scale * np.log(residual / (residual - c * c / d)) - 0.5 * np.log(d / RIDGE)
    cross = gram[1:, 1:]
    det = d[:, None] * d - cross * cross
    mu = (c[:, None] * d - cross * c) / det
    removed = mu * c[:, None] + mu.T * c
    pair = scale * np.log(residual / (residual - removed)) - 0.5 * np.log(
        det / RIDGE**2
    )
    return single, pair, mu


def mixture(scores):
    return float(logsumexp(scores) - np.log(scores.size))


def compare(t, y, peaks, eclipse):
    """Compare the common full light curve. Order of components has no prior weight."""
    # The last bank is a secondary eclipse at the primary's period.
    clocks = np.vstack([bank(t, peak) for peak in [*peaks, eclipse]])
    curves = profile(t, clocks)
    m = len(GRID)
    p, h, _ = clocks[:m].T[:, :, None]
    odd = np.rint((t - h) / p).astype(int) % 2
    gram, n = contrasts(
        t, np.vstack([-y, curves, curves[:m] * odd, curves[:m] * (1 - odd)])
    )
    one, two, depth = evidence(gram, n)
    # Tie the frequency perturbation of the two eclipses, leave durations/epochs free.
    eb = two[:m, -3 * m : -2 * m][GRID[:, 0, None] == GRID[:, 0]]
    alternating = np.diag(two[-2 * m : -m, -m:])
    stop = len(peaks) * m
    i, j = np.triu_indices(stop, 1)
    keep = (i // m != j // m) & (np.abs(clocks[j, 0] / clocks[i, 0] - 1) >= 0.005)
    i, j = i[keep], j[keep]
    if not len(i):
        return None
    winner = np.argmax(two[i, j])
    a, b = i[winner], j[winner]
    log_pair = mixture(two[i, j])
    log_best = max(0.0, mixture(one[:stop]), mixture(eb), mixture(alternating))
    # Require both fitted signed depths to describe dips. No positivity truncation in the integral.
    if min(depth[a, b], depth[b, a]) <= 0:
        return None
    return log_pair - log_best, clocks[[a, b]], np.array([depth[a, b], depth[b, a]])


def independent_events(t, y, clock, other, depth, scatter):
    """Require both components to repeat in isolated, locally bracketed events."""

    def offsets(row):
        p, h, _ = row
        k = np.rint((t - h) / p).astype(int)
        return k - k.min(), t - h - k * p

    cycle, x = offsets(clock)
    _, z = offsets(other)
    # Discard the competitor, including one cadence on each side.
    good = np.abs(z) > other[2] / 2 + DT
    half = clock[2] / 2
    inside = good & (np.abs(x) <= 0.72 * half)
    before = good & (x < -half - DT) & (x >= -3 * half - 2 * DT)
    after = good & (x > half + DT) & (x <= 3 * half + 2 * DT)

    def group(mask):
        count = np.bincount(cycle, weights=mask)
        avg = np.bincount(cycle, weights=y * mask) / np.maximum(count, 1)
        return count, avg

    count, dip = group(inside)
    nl, left = group(before)
    nr, right = group(after)
    ok = (count >= 1) & (nl >= 2) & (nr >= 2)
    d = ((left + right) / 2 - dip)[ok]
    if len(d) < 4:
        return False
    median = np.median(d)
    noise = max(
        1.4826 * np.median(np.abs(d - median)), scatter / np.sqrt(np.median(count[ok]))
    )
    # Require comparable positive depths on both sides of the time baseline.
    late = np.flatnonzero(ok) >= (cycle.max() + 1) / 2
    return bool(
        0.42 * depth < median < 1.65 * depth
        and median * np.sqrt(len(d)) >= 8 * noise
        and all(
            part.size and np.median(part) > 0.25 * depth for part in (d[late], d[~late])
        )
    )


def accepted(t, y, peaks, eclipse, scatter):
    result = compare(t, y, peaks, eclipse)
    if result is None:
        return []
    advantage, clocks, depths = result
    if advantage < 25:
        return []
    if not all(
        independent_events(t, y, clocks[k], clocks[1 - k], depths[k], scatter)
        for k in range(2)
    ):
        return []
    return clocks.tolist()
