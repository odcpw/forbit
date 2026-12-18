"""Research ranking of existing nominations under competing explanations."""

from pathlib import Path
import sys

import numpy as np
from scipy.special import log_ndtr, logsumexp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint"))
import clocks

# A single slope for the whole visit. Reuse the selective trial's prior.
SLOPES = np.arange(-5, 6) / 8
LOG_PRIOR = -0.5 * (SLOPES / 0.28) ** 2
LOG_PRIOR -= logsumexp(LOG_PRIOR)
DILUTION = np.array([0.15, 0.40, 0.70, 1.0])
LOG_DEPTH = np.log([0.15, 0.25, 0.40, 0.20])


def positive(z, scale):
    """Log likelihood ratio for an extra nonnegative amplitude in noise units."""
    r = scale**2
    u = z * np.sqrt(r / (1 + r))
    return 0.5 * (u**2 - np.log1p(r)) + log_ndtr(u) + np.log(2.0)


def secondary(a, lead, phases, shift, depth):
    """Marginalize a fainter eclipse at the same orbital phase in both bands."""
    period, width = lead["period"], lead["duration"]
    # A circular prefix integral evaluates adjacent boxes for all phases and
    # drift offsets with one sort. The width is 80% of the primary duration.
    p = (a.t - lead["epoch"]) % period
    idx = np.argsort(p)
    half = 0.4 * width
    edges = (
        phases[None, :, None] * period
        + shift[:, None, None]
        + half * np.array([-3, -1, 1, 3])
    )
    turns, remainder = np.divmod(edges, period)
    points = np.searchsorted(p[idx], remainder)

    def boxes(v):
        prefix = np.r_[0.0, np.cumsum(v[idx])]
        return np.diff(prefix[points] + turns * prefix[-1], axis=-1)

    n = np.diff(points + turns * len(p), axis=-1)
    w = boxes(a.w)
    good = (n >= 2).all(axis=-1) & (w > 0).all(axis=-1)
    w = np.where(good[..., None], w, 1.0)
    contrast = np.array([0.5, -1.0, 0.5])
    d = (boxes(a.y * a.w) / w) @ contrast
    sd = np.sqrt((1 / w) @ (contrast**2))
    return np.where(good, positive(d / sd, 0.5 * depth / sd), 0.0)


def activity(a, lead):
    """Search for a broad phase-locked trough outside the event."""
    phase = (a.t - lead["epoch"]) / lead["period"]
    x = -np.cos(2 * np.pi * phase)
    w = np.where(
        np.abs(phase - np.rint(phase)) * lead["period"] > lead["duration"],
        a.w,
        0.0,
    )
    # Remove arbitrary segment levels from the regressor. Under the weighted
    # inner product this also projects those offsets out of the response.
    _, j = np.unique(a.segment, return_inverse=True)
    weight = np.bincount(j, w)
    mean = np.bincount(j, w * x) / np.where(weight > 0, weight, 1)
    x -= mean[j]
    info = (x * w) @ x
    if info <= 0:
        return 0.0
    z = ((x * w) @ a.y) / np.sqrt(info)
    return float(positive(z, 0.5 * lead["diagnostics"]["K"]["depth"] * np.sqrt(info)))


def repeat(k, t, lead):
    """Predict the later contrast. Return null if the primary cannot be tested."""
    stats = lead["diagnostics"]["K"]
    depth, info = stats["depth"], stats["information"]
    if t is None or depth <= 0 or info <= 0:
        return None
    width = lead["duration"]
    span = k.t[-1] - k.t[0]
    if span <= 0 or k.t[-1] >= t.t[0]:
        raise ValueError("Expected an independent later observation")
    center = (k.t[0] + k.t[-1]) / 2
    # Constant drift offset within this single sector.
    shift = SLOPES * width * (0.5 * (t.t[0] + t.t[-1]) - center) / span
    p = lead["period"]
    phase = (t.t - lead["epoch"] - shift[:, None]) / p
    cycle = np.rint(phase).astype(np.int64)
    x = (phase - cycle) * (p / width)
    inside = np.abs(x) < 0.5
    side = (np.abs(x) >= 0.5) & (np.abs(x) < 1.5)
    left = side & (x < 0)
    right = side & (x > 0)
    valid = np.logical_and.reduce([m.sum(1) >= 2 for m in (inside, left, right)])
    if np.exp(LOG_PRIOR) @ valid < 0.5:
        return None

    def level(m):
        w = m @ t.w
        var = 1 / np.where(w > 0, w, 1)
        return (m @ (t.y * t.w)) * var, var

    main, vm = level(inside)
    lo, vl = level(left)
    hi, vh = level(right)
    precision = np.where(valid, 1 / (vm + 0.25 * (vl + vh)), 0.0)
    expected = 0.5 * depth * np.sqrt(precision)
    if np.exp(LOG_PRIOR) @ expected < 1.5:
        return None
    z = ((lo + hi) / 2 - main) * np.sqrt(precision)
    mu = depth * DILUTION
    r = 1 + precision[:, None] * (DILUTION**2 / info + (0.2 * mu) ** 2)
    ell = 0.5 * (
        z[:, None] ** 2
        - (z[:, None] - np.sqrt(precision[:, None]) * mu) ** 2 / r
        - np.log(r)
    )
    terms = LOG_PRIOR + logsumexp(ell + LOG_DEPTH, axis=1)
    support = logsumexp(terms)
    weights = terms - support
    multi = np.array([len(np.unique(c[m])) >= 2 for c, m in zip(cycle, inside)])
    # Single events give weaker credit. Cap the leverage of a missed prediction.
    credit = 6.0 if np.exp(weights) @ multi >= 0.5 else 1.0
    return float(np.clip(support, -3.0, credit)), weights, shift


def displacement(z):
    """Two-dimensional normal offset with isotropic random direction."""
    if z is None:
        return 0.0
    return float(0.4 * z**2 - np.log(5.0))


def alternating(z):
    """Signed normal prior on the odd minus even contrast."""
    if z is None:
        return 0.0
    return float(0.4 * z**2 - 0.5 * np.log(5.0))


def competing(k, t, lead, options, visit):
    stats = lead["diagnostics"]["K"]
    # Approximately half a duration apart across the Kepler baseline.
    limit = 0.5 * lead["duration"] / (k.t[-1] - k.t[0])
    runner = next(
        (
            f
            for f in options
            if not f["alternatives"] and abs(f["period"] / lead["period"] - 1) > limit
        ),
        None,
    )
    support = 0.0 if visit is None else visit[0]
    other = -np.inf
    if runner:
        forecast = repeat(k, t, runner) if visit is not None else None
        rival_support = 0.0 if forecast is None else forecast[0]
        other = 0.5 * (runner["fit"] - lead["fit"]) + rival_support - support

    nphase = int(np.clip(np.ceil(0.6 * lead["period"] / lead["duration"]), 9, 161))
    phases = np.linspace(0.38, 0.62, nphase)
    sec = secondary(k, lead, phases, np.zeros(1), stats["depth"])[0]
    offset = displacement(stats.get("centroid"))
    odd = alternating(stats.get("alternating"))
    if visit is not None:
        _, weights, shift = visit
        # Average over the same drift posterior for each later diagnostic.
        additional = secondary(t, lead, phases, shift, 0.7 * stats["depth"])
        sec += logsumexp(weights[:, None] + additional, axis=0)
        diag = [
            clocks.diagnostics(t, dict(lead, epoch=lead["epoch"] + dt)) for dt in shift
        ]
        offset += logsumexp(weights + [displacement(d["centroid"]) for d in diag])
        odd += logsumexp(weights + [alternating(d["alternating"]) for d in diag])
    eclipse = np.logaddexp(logsumexp(sec) - np.log(len(phases)), odd) - np.log(2)
    return {
        "noise": np.log(1.5) - np.log1p(lead["fit"] / 3) - support,
        "artifact": np.log(0.25) - support,
        "binary": np.log(0.20) + eclipse,
        "blend": np.log(0.12) + offset,
        "activity": np.log(0.08) + activity(k, lead),
        "other period": np.log(0.35) + other,
    }


def decide(first, later, options):
    """Hold K period and eligibility fixed. Return ranked choice and largest term."""
    lead = next((fit for fit in options if not fit["alternatives"]), None)
    if lead is None:
        return [None, 0.0], "unselected"
    k = clocks.prepare(first)
    t = clocks.prepare(later) if later is not None and len(later[1]) else None
    if k.name != "K" or (
        t is not None and (t.name != "T" or np.any(t.segment != t.segment[0]))
    ):
        raise ValueError("Expected K and at most one later T sector")
    visit = repeat(k, t, lead)
    alternatives = competing(k, t, lead, options, visit)
    # A bounded influence for each diagnostic reflects unmodelled red noise.
    logits = np.minimum(list(alternatives.values()), 8.0)
    score = -float(logsumexp(logits))
    if not np.isfinite(score):
        raise ValueError("Nonfinite rank")
    dominant = max(alternatives, key=alternatives.get)
    reason = dominant if alternatives[dominant] > 0 else "target-like"
    return [float(lead["period"]), round(score, 8)], reason
