"""Predict later observations from each K hypothesis. No production imports or writes."""

from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint"))
import clocks

# A common slope across all later visits. Units of event duration per
# primary observing span. Marginalize the clock, never choose the best T shift.
SLOPES = np.arange(-5, 6) / 8
CLOCK_WEIGHTS = np.exp(-0.5 * (SLOPES / 0.28) ** 2)
CLOCK_WEIGHTS /= CLOCK_WEIGHTS.sum()
DILUTION = np.array([0.15, 0.40, 0.70, 1.0])
DEPTH_WEIGHTS = np.array([0.15, 0.25, 0.40, 0.20])


def rank(fit):
    """Same monotone compression in both arms. Large K peaks include artifacts."""
    return float(5 * np.log1p(max(0.0, fit) / 5))


def later(primary, t, fit):
    """Evidence for a pre-existing clock vs no repeat, with dilution and drift."""
    stats = fit["diagnostics"]["K"]
    depth = stats["depth"]
    if t is None or depth <= 0 or not stats["information"]:
        return 0.0, "no forecast"
    span = primary.t[-1] - primary.t[0]
    if span <= 0 or primary.t[-1] >= t.t[0]:
        raise ValueError("Non-independent or unordered observations")
    center = (primary.t[0] + primary.t[-1]) / 2
    p = fit["period"]
    duration = fit["duration"]
    cycle = np.rint((t.t - fit["epoch"]) / p)
    event = fit["epoch"] + cycle * p
    x = (t.t - event) / duration
    slope = (event - center) / span
    # Limit work to the union of accessible event and sideband windows.
    mask = abs(x) < 1.5 + abs(slope) * max(abs(SLOPES))
    if not mask.any():
        return 0.0, "no samples"
    x, slope, w, y, cycle = (a[mask] for a in (x, slope, t.w, t.y, cycle))
    offsets = x[None, :] - SLOPES[:, None] * slope[None, :]
    inside = abs(offsets) < 0.5
    left = (offsets >= -1.5) & (offsets < -0.5)
    right = (offsets >= 0.5) & (offsets < 1.5)

    # Symmetric baseline to reduce sensitivity to local slopes. Both
    # sides and the dip must be observed for the clock to carry weight.
    def level(region):
        weight = region @ w
        good = (region.sum(axis=1) >= 2) & (weight > 0)
        return (
            (region @ (w * y)) / np.maximum(weight, 1.0),
            1 / np.maximum(weight, 1.0),
            good,
        )

    main, mv, mi = level(inside)
    low, lv, li = level(left)
    high, hv, hi = level(right)
    var = mv + 0.25 * (lv + hv)
    usable = mi & li & hi
    precision = np.where(usable, 1 / var, 0.0)
    d = 0.5 * (low + high) - main
    expected = 0.5 * depth * np.sqrt(precision)
    if CLOCK_WEIGHTS[usable].sum() < 0.5 or CLOCK_WEIGHTS @ expected < 1.5:
        return 0.0, "low sensitivity"
    z = d * np.sqrt(precision)
    # Gaussian predictive distribution: propagate the primary depth error
    # and allow a further 20 percent band/shape mismatch at each depth.
    mu = depth * DILUTION
    extra = DILUTION**2 / stats["information"] + (0.2 * mu) ** 2
    r = 1 + precision[:, None] * extra
    ell = 0.5 * (
        z[:, None] ** 2
        - (z[:, None] - np.sqrt(precision[:, None]) * mu) ** 2 / r
        - np.log(r)
    )
    clock = logsumexp(ell, b=DEPTH_WEIGHTS, axis=1)
    support = float(logsumexp(clock, b=CLOCK_WEIGHTS))
    if support < 0:
        # Even a missed deep event is inconclusive when a plausible clock
        # falls in a gap, or dilution could conceal a repeat.
        strong = (expected >= 3) & (z < expected - 2)
        if CLOCK_WEIGHTS[strong].sum() >= 0.8 and support < -1:
            return max(-8.0, 2 * support), "inconsistent"
        return 0.0, "inconclusive"
    if support < 1.5:
        return 0.0, "inconclusive"
    # Test possible contaminants at the highest posterior timing component.
    # This is a diagnostic veto on credit, not an extra search for a gain.
    best = int(np.argmax(clock + np.log(CLOCK_WEIGHTS)))
    fit2 = dict(
        fit,
        period=p * (1 + SLOPES[best] * duration / span),
        epoch=fit["epoch"] + SLOPES[best] * duration * (fit["epoch"] - center) / span,
    )
    check = clocks.diagnostics(t, fit2)
    if any((check[key] or 0) > 4.5 for key in ("centroid", "alternating", "opposite")):
        return 0.0, "competing explanation"
    if len(np.unique(cycle[inside[best]])) < 2 or check["effective"] < 1.4:
        return 0.0, "single event"
    return min(10.0, support), "repeated"


def decide(curves, periods):
    """K establishes one nomination. T can adjust priority or rescue a weak case."""
    if [a[0] for a in curves] not in (["K"], ["K", "T"]):
        raise ValueError("Expected K then optional T")
    candidates = clocks.compare(curves[:1], periods)[0]
    primary = clocks.prepare(curves[0])
    t = clocks.prepare(curves[1]) if len(curves) > 1 and len(curves[1][1]) else None
    winner = next((fit for fit in candidates if not fit["alternatives"]), None)
    if winner:
        old = [winner["period"], rank(winner["fit"])]
        delta, reason = later(primary, t, winner)
        # No unilateral veto or period swap from a later series.
        return old, [old[0], old[1] + delta], reason
    # Permit only the top K-only near miss. Its other checks must all pass.
    backup = max(
        (
            fit
            for fit in candidates
            if fit["alternatives"] == ["noise competitive"]
            and fit["fit"] >= -6
            and fit["diagnostics"]["K"]["z"] >= 3.5
        ),
        key=lambda fit: fit["fit"],
        default=None,
    )
    if backup:
        delta, reason = later(primary, t, backup)
        if reason == "repeated" and delta + backup["fit"] >= 4:
            return (
                [None, 0.0],
                [backup["period"], rank(delta + backup["fit"] - 4)],
                "rescued",
            )
    return [None, 0.0], [None, 0.0], "unselected"
