"""Timing from earlier positive events. Later windows are predictions, never a search."""

from dataclasses import dataclass

import numpy as np
from data import DT, require

MINUTE = 1 / 1440


@dataclass(frozen=True)
class Clock:
    origin: float
    period: float
    covariance: np.ndarray
    jitter: float

    def centers(self, start, stop, offset):
        """Include real gaps inside each sector. No imputation between sectors."""
        first = np.ceil((start - self.origin) / self.period - offset)
        last = np.ceil((stop - self.origin) / self.period - offset)
        for i in range(int(first), int(last)):
            n = i + offset
            v = np.array([1, n])
            sigma = np.sqrt(self.jitter**2 + v @ self.covariance @ v)
            yield i, self.origin + n * self.period, sigma


def earlier(times, errors):
    # Recover the integer cycle map using early times only, without the
    # catalogue period. Equivalent multiples give the same positive events.
    t = times - times[0]
    require(len(t) >= 12 and np.all(np.diff(t) > 0), "inadequate ground series")
    err = np.hypot(errors, MINUTE)
    lo, hi = 0.5, 10.0
    fits = []
    for span in range(int(np.ceil(t[-1] / hi)), int(t[-1] / lo) + 1):
        n = np.rint(t * span / t[-1]).astype(int)
        if np.any(np.diff(n) < 1) or np.gcd.reduce(n) != 1:
            continue
        design = np.column_stack((np.ones(len(t)), n))
        a = design / err[:, None]
        (z, p) = np.linalg.lstsq(a, t / err, rcond=None)[0]
        residual = t - z - n * p
        if lo <= p <= hi and np.max(abs(residual)) < p / 10:
            chi = np.sum((residual / err) ** 2)
            scale = max(1.0, chi / (len(t) - 2))
            cov = scale * np.linalg.inv(a.T @ a)
            jitter = max(MINUTE, scatter(residual))
            fits.append((chi, scale, Clock(z + times[0], p, cov, jitter)))
    require(len(fits), "no isolated cycle map")
    fits.sort(key=lambda f: f[0])
    chi, scale, c = fits[0]
    require(len(fits) == 1 or fits[1][0] - chi > 25 * scale, "ambiguous ground map")
    return c


def scatter(a):
    return 1.4826 * np.median(abs(np.asarray(a) - np.median(a)))


def profile(t, width):
    """Average a trapezoid with 15% ingress over each two-minute integration."""
    x = abs(t)
    out = np.zeros_like(x, dtype=float)
    inside = x < (width + DT) / 2
    x = x[inside]
    edge = width * 0.5
    ramp = width * 0.15

    def integral(z):
        return (np.maximum(z, 0) ** 2 - np.maximum(z - ramp, 0) ** 2) / (2 * ramp)

    out[inside] = (integral(edge - x + DT / 2) - integral(edge - x - DT / 2)) / DT
    return out


def chunk(series, center, extent):
    _, _, times, flux, err = series
    l, r = times.searchsorted([center - 1.4 * extent, center + 1.4 * extent])
    return times[l:r] - center, flux[l:r], err[l:r]


def covered(t, extent):
    u = t / extent
    return (
        np.sum(abs(u) <= 0.5) >= 0.85 * extent / DT
        and np.sum((u < -0.7) & (u >= -1.4)) >= 0.65 * 0.7 * extent / DT
        and np.sum((u > 0.7) & (u <= 1.4)) >= 0.65 * 0.7 * extent / DT
    )


def fit(data, width, shift=0):
    """Fit a free local intercept and slope plus a negative-going template."""
    t, flux, err = data
    a = np.column_stack((np.ones(len(t)), t / width, -profile(t - shift, width)))
    x = a / err[:, None]
    y = flux / err
    inv = np.linalg.inv(x.T @ x)
    op = inv @ x.T
    beta = op @ y
    offset = beta[0] + beta[1] * shift / width
    depth = beta[2]
    require(offset > 0, "nonpositive continuum")
    frac = depth / offset
    # Delta method for fractional depth, retaining continuum uncertainty.
    weights = (op[2] - frac * (op[0] + op[1] * shift / width)) / offset
    formal = np.linalg.norm(weights)
    residual = y - x @ beta
    leverage = np.sum(x * op.T, axis=1)
    # Sum overlapping 10-cadence influence blocks. Zero padding gives
    # triangular serial weights and keeps actual gaps in the time axis.
    index = np.rint((t - t[0]) / DT).astype(int)
    influence = np.bincount(index, weights * residual / (1 - leverage))
    red = np.linalg.norm(np.convolve(influence, np.ones(10))) / np.sqrt(10)
    return frac, max(formal, red), residual @ residual


@dataclass(frozen=True)
class Signal:
    width: float
    depth: float
    spread: float
    floor: float


def calibrate(clock, series):
    # Select duration using identical cadences for all widths, then
    # measure the depth and off-phase scatter with that duration fixed.
    upper = min(240 * MINUTE, clock.period / 10)
    start, stop = series[:2]
    sections = [
        chunk(series, center, upper) for _, center, _ in clock.centers(start, stop, 0)
    ]
    sections = [d for d in sections if covered(d[0], upper)]
    require(len(sections) >= 3, "insufficient early sector calibration")
    grid = np.arange(40 * MINUTE, upper + 1e-10, 4 * MINUTE)
    scores = np.array([[fit(d, w)[2] for w in grid] for d in sections])
    width = grid[
        np.argmin(np.median(scores - scores.min(axis=1, keepdims=True), axis=0))
    ]

    def observed(offset):
        for _, center, _ in clock.centers(start, stop, offset):
            d = chunk(series, center, width)
            if covered(d[0], width):
                yield fit(d, width)[0]

    signal = list(observed(0))
    null = [*observed(0.25), *observed(0.75)]
    require(len(signal) >= 3 and len(null) >= 6, "too few early events")
    depth = np.median(signal)
    spread = scatter(signal)
    floor = max(scatter(null), abs(np.median(null)))
    if depth <= 6 * max(spread, floor):
        return None
    return Signal(width, depth, spread, floor)


def status(data, sigma, signal):
    if not covered(data[0], signal.width):
        return "gap"
    if 3 * sigma > signal.width / 4:
        return "timing_hold"
    # A range check across timing offsets, never an optimization over them.
    shifts = np.linspace(-3 * sigma, 3 * sigma, 9)
    if not all(covered(data[0] - shift, signal.width) for shift in shifts):
        return "gap"
    trials = [fit(data, signal.width, shift) for shift in shifts]
    depth, uncertainty = np.array(trials)[:, :2].T
    margin = 3 * np.hypot(np.maximum(signal.floor, uncertainty), signal.spread)
    if np.all(abs(depth - signal.depth) + margin < signal.depth / 2):
        return "dip"
    if np.all(abs(depth) + margin < signal.depth / 2):
        return "quiet"
    return "uncertain"
