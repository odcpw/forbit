"""Estimate the clock of a nominated host without changing its review rank."""

from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "joint"), str(HERE.parent / "design")]
import clocks
import rivals

# Units of one fitted eclipse duration at the centre and over the primary span.
OFFSET, DRIFT = (
    x.ravel() for x in np.meshgrid(np.arange(-4, 5) / 12, np.arange(-10, 11) / 12)
)
LOG_WEIGHT = -0.5 * ((OFFSET / 0.16) ** 2 + (DRIFT / 0.28) ** 2)
LOG_WEIGHT -= logsumexp(LOG_WEIGHT)


def _trains(k, lead, half):
    """Local straight lines profiled separately around each potential eclipse."""
    p = lead["period"]
    d = lead["duration"]
    center = (k.t[0] + k.t[-1]) / 2
    span = k.t[-1] - k.t[0]
    nominal = lead.get("nominal", p)
    step = p / 2 if half else p
    # Keep the same disjoint windows for every explanation. The short train
    # includes all potential events. The original train sees only even ones.
    index = np.rint((k.t - lead["epoch"]) / step).astype(np.int64)
    x = (k.t - (lead["epoch"] + index * step)) / d
    keep = np.abs(x) < min(2.1, 0.5 * step / d)
    if not np.any(keep):
        return None
    x, w, y, cycle = (a[keep] for a in (x, k.w, -k.y, index))
    edges = np.r_[0, np.flatnonzero(np.diff(cycle)) + 1]
    event = cycle[edges]
    anchor = lead["epoch"] + event * step
    u = (anchor - center) / span
    # Place the slope prior at the bank period while keeping the midtime
    # of the box fit fixed. The selected peak already moved along its grid.
    correction = (nominal / p - 1) * span / d
    shifts = OFFSET[:, None] + (DRIFT[:, None] + correction) * u

    def sums(a):
        return np.add.reduceat(a, edges, axis=-1)

    # Residualize y and each template against the constant and local time.
    group = np.cumsum(np.r_[0, np.diff(cycle) != 0])
    total = sums(w)
    linear = x - (sums(x * w) / total)[group]
    var = sums(linear**2 * w)
    use = (np.diff(np.r_[edges, len(x)]) >= 5) & (var > total * 0.01)
    if not np.any(use):
        return None
    var = np.where(use, var, 1)
    y = y - (sums(y * w) / total)[group] - linear * (sums(y * w * linear) / var)[group]
    # Bound temporary matrices on retained full-mission curves.
    wy = np.empty_like(shifts)
    info = np.empty_like(shifts)
    chunk = max(1, 500000 // len(x))
    for start in range(0, len(shifts), chunk):
        row = slice(start, start + chunk)
        dist = np.abs(x - shifts[row, group])
        # A box convolved with a box one-quarter as wide.
        shape = np.clip((0.625 - dist) * 4, 0, 1)
        wy[row] = sums(shape * (w * y))
        info[row] = (
            sums(shape**2 * w)
            - sums(shape * w) ** 2 / total
            - sums(shape * (w * linear)) ** 2 / var
        )
    safe = use & (info > 1e-7 * total)
    return event if half else 2 * event, np.where(safe, wy, 0), np.where(safe, info, 0)


def _fit(data, which):
    event, score, info = data
    mask = (event % which[0]) == which[1]
    if mask.sum() < 2:
        return None
    s, i = score[:, mask].sum(axis=1), info[:, mask].sum(axis=1)
    z = s / np.sqrt(np.where(i > 0, i, 1))
    terms = LOG_WEIGHT + rivals.positive(z, 0.01 * np.sqrt(i))
    evidence = float(logsumexp(terms))
    mass = np.exp(terms - evidence)
    mode = int(terms.argmax())
    covered = np.count_nonzero(info[mode, mask] > 0)
    if covered < 2 or evidence <= 0:
        return None
    return evidence, float(mass @ DRIFT), float(mass @ OFFSET)


def _refined(k, lead, factor, fit):
    p, d = lead["period"], lead["duration"]
    span = k.t[-1] - k.t[0]
    center = 0.5 * (k.t[0] + k.t[-1])
    scale = lead.get("nominal", p) / p + fit[1] * d / span
    parity = 1 if factor == (4, 2) else 0
    epoch = center + (lead["epoch"] + parity * p - center) * scale + fit[2] * d
    period = p * scale * factor[0] / 2
    return dict(period=period, epoch=epoch, duration=d, fit=lead["fit"])


def resolve(first, later, options):
    """Return one period for an existing nominee, else abstain."""
    lead = next((o for o in options if not o["alternatives"]), None)
    if lead is None:
        return None
    p = float(lead["period"])
    k = clocks.prepare(first)
    span = k.t[-1] - k.t[0]
    if k.name != "K" or not np.isfinite(p) or p <= 0:
        raise ValueError("invalid primary")
    if span < 2 * p:
        return p
    d = lead["duration"]

    def present(ratio):
        return any(abs(o["period"] / (p * ratio) - 1) * span < d for o in options)

    short = p >= 8 * d and present(0.5)
    data = _trains(k, lead, short)
    if data is None:
        return p
    canonical = (2, 0)
    base = _fit(data, canonical)
    if base is None:
        return p
    best = _refined(k, lead, canonical, base)
    alternatives = []
    if short:
        alternatives.append((1, 0))
    if present(2):
        alternatives.extend([(4, 0), (4, 2)])
    best_gain = 0.0
    for factor in alternatives:
        fit = _fit(data, factor)
        if not fit:
            continue
        # Require evidence in K alone. Two possible doubled clocks share
        # one prior allocation. Ignore later data unless both are measurable.
        gain = fit[0] - base[0] - np.log(3 if factor[0] == 1 else 6)
        if gain <= 0:
            continue
        contender = clocks.assess(_refined(k, lead, factor, fit), [k])
        if contender["alternatives"]:
            continue
        if later is not None and len(later[1]):
            t = clocks.prepare(later)
            a = rivals.repeat(
                k, t, clocks.assess(_refined(k, lead, canonical, base), [k])
            )
            b = rivals.repeat(k, t, contender)
            if a is not None and b is not None:
                gain += min(0.0, b[0] - a[0])
        if gain > best_gain:
            best, best_gain = contender, gain
    return float(best["period"])
