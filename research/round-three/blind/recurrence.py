"""Late, fixed-ephemeris event measurements and the early odd/even baseline."""

from dataclasses import dataclass

import numpy as np

CADENCE = 1765.46 / 86400
SHIFTS = 16


@dataclass
class Events:
    cycle: np.ndarray
    depth: np.ndarray
    variance: np.ndarray


def noise(curve):
    dt = np.diff(curve.t)
    adjacent = (dt[:-1] < 0.03) & (dt[1:] < 0.03)
    differences = np.diff(curve.flux, 2)[adjacent]
    flux_sigma = (
        np.median(abs(differences)) / (0.67449 * np.sqrt(6)) if len(differences) else 0
    )
    return float(max(1e-6, flux_sigma, np.median(curve.precision)))


def events(curve, q, epoch, width, scatter):
    """A fixed, exposure-averaged box and local linear trend per covered event.

    Return the dip coefficient and a diagonal variance proxy, in fractional
    units of the prepared curve. Do not recenter at a nearby observed dip.
    """
    width = min(width, 0.25 * q)
    cycle = np.rint((curve.t - epoch) / q).astype(np.int64)
    time = curve.t - (epoch + cycle * q)
    window = abs(time) <= min(0.45 * q, 2 * width)
    if not window.any():
        return Events(np.empty(0, dtype=int), np.empty(0), np.empty(0))
    t = time[window]
    x = t / width
    y = -curve.flux[window]
    template = (
        np.minimum(t + CADENCE / 2, width / 2) - np.maximum(t - CADENCE / 2, -width / 2)
    ).clip(min=0) / CADENCE
    first = cycle[window][0]
    ids = cycle[window] - first

    def sums(a):
        return np.bincount(ids, weights=a)

    n = sums(np.ones_like(x))
    a = sums(x)
    b = sums(x * x)
    determinant = n * b - a * a
    h = sums(template)
    k = sums(x * template)
    # Remove the local constant and slope from the event template.
    intercept = (b * h - a * k) / determinant.clip(min=1e-9)
    slope = (n * k - a * h) / determinant.clip(min=1e-9)
    residual = template - intercept[ids] - slope[ids] * x
    norm = sums(residual**2)
    good = (
        (determinant > 1e-8)
        & (norm > 0.1)
        & (n >= 4)
        & (sums((template > 0.1).astype(float)) >= 1)
        & (sums((template == 0) & (x < 0)) >= 1)
        & (sums((template == 0) & (x > 0)) >= 1)
    )
    depth = sums(y * residual)[good] / norm[good]
    variance = scatter**2 / norm[good]
    return Events(first + np.flatnonzero(good), depth, variance)


def mean_and_error(depth, variance):
    """Correlated residuals remain possible. Scores are descriptive, not p-values."""
    return np.mean(depth), np.sqrt(
        max(np.mean(variance), np.var(depth, ddof=1)) / len(depth)
    )


def odd_even(early, peak):
    """Standard doubling rival, using event scatter and a white-noise floor."""
    differences = []
    for curve in early:
        z = events(curve, peak["period"], peak["epoch"], peak["width"], noise(curve))
        even = (z.cycle % 2) == 0
        if min(even.sum(), (~even).sum()) < 2:
            continue
        a, u = mean_and_error(z.depth[even], z.variance[even])
        b, v = mean_and_error(z.depth[~even], z.variance[~even])
        differences.append((a - b) / np.hypot(u, v))
    return float(sum(differences) / np.sqrt(max(1, len(differences))))


def evidence(z, midpoint):
    before = z.cycle <= midpoint
    coverage = {
        "events": len(z.depth),
        "covered_halves": bool(before.any() and (~before).any()),
    }
    if len(z.depth) < 3:
        return coverage
    mean, se = mean_and_error(z.depth, z.variance)
    both = z.depth[before].sum() > 0 and z.depth[~before].sum() > 0
    return coverage | {
        "score": float(mean / se),
        "both_halves": bool(both),
        "positive": int(np.sum(z.depth > 0)),
    }


def later(curve, clock):
    """Check one early prediction with no phase, width or period re-fitting.

    Sixteen equally spaced phases include the prediction. Their scores are
    dependent controls and may also see real secondary eclipses. Their ranks
    do not constitute a null calibration.
    """
    q, e, w = [clock[key] for key in ("period", "epoch", "width")]
    scale = noise(curve)
    mid = (curve.t[0] + curve.t[-1]) / 2
    result = []
    for phase in np.arange(SHIFTS) / SHIFTS:
        h = e + phase * q
        z = events(curve, q, h, w, scale)
        result.append(evidence(z, (mid - h) / q))
    prediction = result[0]
    others = [r["score"] for r in result[1:] if "score" in r and r["covered_halves"]]
    if (
        "score" not in prediction
        or not prediction["covered_halves"]
        or len(others) < 12
    ):
        return prediction | {
            "phases": len(others)
            + int("score" in prediction and prediction["covered_halves"]),
            "repeated": None,
        }
    rank = 1 + sum(s >= prediction["score"] for s in others)
    return prediction | {
        "rank": rank,
        "phases": len(others) + 1,
        "repeated": bool(
            prediction["score"] >= 5
            and prediction["both_halves"]
            and prediction["positive"] >= 2
            and rank <= 2
        ),
    }
