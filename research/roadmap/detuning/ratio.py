"""Shape information left after profiling a two-to-one eclipse ambiguity."""

import sys
from pathlib import Path

import numpy as np
from scipy.special import ndtri

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint17"))
import model


def _radius(x, y):
    """Bound the sup distance to an even unimodal pulse plus an arbitrary line.

    x is ordered in submitted durations. Each valid window has at least
    two samples before -0.8 and two after +0.8. The center is free up
    to 0.75 durations from the submitted event.
    """
    i, j = np.triu_indices(len(x), 1)
    middle = (x[i] + x[j]) / 2
    order = np.argsort(middle)
    mid = middle[order]
    # A tied center imposes both constraints and cannot improve either
    # neighboring open interval. Keep coincident midpoints together.
    left = float(mid[mid < 0].max(initial=-0.75))
    right = float(mid[mid > 0].min(initial=0.75))
    cuts = (mid[:-1] < mid[1:]) & (mid[:-1] < 0.75) & (mid[1:] > -0.75)
    distance = (x[j] - x[i])[order]
    slope = (y[j] - y[i])[order] / distance
    rate = 2 / distance

    def feasible(r):
        # For splits after each possible midpoint, compare the minimum
        # admissible baseline slope to the maximum admissible one.
        spread = r * rate
        lower = np.maximum.accumulate((slope - spread)[:0:-1])[::-1]
        upper = np.minimum.accumulate((slope + spread)[:-1])
        return np.any(cuts & (lower <= upper))

    if feasible(0):
        return 0.0, 0.0, left, right
    lo, hi = 0.0, float(np.ptp(y) * 0.5)
    for _ in range(40):
        r = (lo + hi) * 0.5
        if feasible(r):
            hi = r
        else:
            lo = r
    return lo, hi, left, right


def _block(t, depth, q, trial):
    noise = model._noise(t, depth, q)
    if noise is None:
        return None
    e = model.Events(
        t, depth, q, trial["period"], trial["epoch"], trial["duration"] * 24 / 24, 2
    )
    if any(len(np.unique(e.quarter[take])) < 2 for take in (e.anchor, ~e.anchor)):
        return None
    lo, hi, left, right = np.array(
        [
            _radius(e.x[e.idx == j], e.y[e.idx == j] / noise)
            for j in range(len(e.anchor))
        ]
    ).T
    # Reference family-wise envelope from individual two-sided tails.
    cutoff = -ndtri(0.025 / (2 * len(e.x)))
    high = lo > cutoff
    anchors = e.anchor
    quarters = len(np.unique(e.quarter[anchors & high]))
    other = len(np.unique(e.quarter[~anchors & high]))
    lower = np.sum(np.maximum(0, lo[anchors] - cutoff) ** 2) / 2
    upper = np.sum(e.count[anchors] * (hi[anchors] + cutoff) ** 2) / 2
    return {
        "anchors": int(anchors.sum()),
        "opposite": int((~anchors).sum()),
        "cutoff": float(cutoff),
        "peak": float(lo[anchors].max()),
        "opposite_peak": float(lo[~anchors].max()),
        "quarters": quarters,
        "opposite_quarters": other,
        "blind_interval": [float(left[anchors].max()), float(right[anchors].min())],
        "kl_min": float(lower),
        "kl_max": float(upper),
    }


def assess(t, depth, q, trial, fit, rivals):
    """Descriptive only. Rejecting the shape family cannot identify the source."""
    out = {"covered": False, "resolved": False}
    if fit["n"] != 2:
        return out
    for label, take in (("early", q <= 11), ("late", q > 11)):
        block = _block(t[take], depth[take], q[take], trial)
        if block is None:
            return out
        out[label] = block
    out["covered"] = True
    out["resolved"] = all(
        out[label]["quarters"] >= 2 and out[label]["opposite_quarters"] == 0
        for label in ("early", "late")
    )
    return out
