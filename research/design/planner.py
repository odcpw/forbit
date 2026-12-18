"""Choose one affordable follow-up using expected binary information per decimal MB."""

from pathlib import Path
import sys

import numpy as np
from scipy.special import entr, ndtr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "selective"))
from selective import CLOCK_WEIGHTS, DEPTH_WEIGHTS, DILUTION, SLOPES

MASS = np.outer(CLOCK_WEIGHTS, DEPTH_WEIGHTS).ravel()


def _profiles(times, dt, center, span, fit, noise, binary=False):
    """Integrate boxes over each exposure. One slope moves a whole train."""
    width = fit["duration"]
    factor = 1 + SLOPES[:, None] * width / span
    period = fit["period"] * factor
    phase = (times - center) - (fit["epoch"] - center) * factor
    distance = abs(phase - period * np.rint(phase / period))
    depth = fit["diagnostics"]["K"]["depth"] / noise

    def eclipse(x, w):
        return depth * np.clip((0.5 * (dt + w) - x) / dt, 0, min(1, w / dt))

    main = eclipse(distance, width)
    if binary:
        other = eclipse(period / 2 - distance, 0.85 * width)
        return [main, main + 0.6 * other]
    return [main]


def _project(profiles):
    """Remove intercept and trend. Retain up to two orthogonal contrasts."""
    trend = np.linspace(-1, 1, profiles.shape[-1])
    trend /= np.linalg.norm(trend)
    profiles -= profiles.mean(axis=1, keepdims=True)
    profiles -= np.outer(profiles @ trend, trend)
    means = CLOCK_WEIGHTS @ profiles.reshape(-1, len(SLOPES), len(trend))
    axes = []
    floor = 1e-10 * max(1.0, float(np.linalg.norm(means)))
    # Start with the projected lead. If it is absent use the strongest alternative.
    # The second axis captures the most distinct remaining prediction.
    for i in range(2):
        norms = np.linalg.norm(means, axis=1)
        j = 0 if i == 0 and norms[0] > floor else int(np.argmax(norms))
        if norms[j] <= floor:
            break
        v = means[j] / norms[j]
        axes.append(v)
        means -= np.outer(means @ v, v)
    if not axes:
        return None
    return profiles @ np.asarray(axes).T


def _cells(z):
    """Quantize a forecast axis with thresholds fixed before any later flux."""
    points = np.sort(np.concatenate([z - 1, z, z + 1]))
    cuts = points[np.linspace(0, len(points) - 1, 17, dtype=int)]
    # Coarse quantiles can merge an isolated alternative with a distant tail.
    # Insert a cut with at least three noise units of clearance on both sides.
    ordered = np.sort(z)
    gaps = np.diff(ordered)
    clear = gaps > 6
    cuts = np.sort(np.r_[cuts, ordered[:-1][clear] + 0.5 * gaps[clear]])
    return np.diff(ndtr(cuts - z[:, None]), axis=1, prepend=0.0, append=1.0)


def _bits(projected):
    """Exact mutual information of the quantized Gaussian mixture forecast."""
    centers = (projected[:, None, :] * DILUTION[:, None]).reshape(
        -1, projected.shape[1]
    )
    # Last component is the zero-repeat forecast. A one-dimensional readout
    # has a single bin on the missing axis.
    x = _cells(np.r_[centers[:, 0], 0.0])
    y = (
        _cells(np.r_[centers[:, 1], 0.0])
        if centers.shape[1] == 2
        else np.ones((len(x), 1))
    )
    n = len(MASS)
    lead = x[:n].T @ (MASS[:, None] * y[:n])
    count = len(centers) // n
    weights = np.r_[np.tile(MASS, count - 1), 1.0] / count
    rest = x[n:].T @ (weights[:, None] * y[n:])
    mixture = 0.5 * (lead + rest)
    gain = entr(mixture).sum() - 0.5 * (entr(lead).sum() + entr(rest).sum())
    return float(np.clip(gain / np.log(2), 0, 1))


def _forecast(visit, center, span, noise, lead, rival):
    length = visit["end"] - visit["start"]
    n = min(4096, int(np.ceil(length * 48)))
    if n <= 2:
        return 0.0
    dt = length / n
    times = visit["start"] + dt * (np.arange(n) + 0.5)
    profiles = _profiles(times, dt, center, span, lead, noise, binary=True)
    if rival is not None:
        profiles.extend(_profiles(times, dt, center, span, rival, noise))
    projected = _project(np.vstack(profiles))
    return 0.0 if projected is None else _bits(projected)


def choose(first, options, inventory):
    """Use the first instrument, its ordered fits and manifest geometry only."""
    visits = sorted(inventory, key=lambda v: (v["start"], v["sector"]))
    if not visits or len({v["sector"] for v in visits}) != len(visits):
        raise ValueError("Expected one entry per sector")
    for v in visits:
        if not (0 < v["bytes"] < np.inf and -np.inf < v["start"] <= v["end"] < np.inf):
            raise ValueError("Invalid cost or time window")
    earliest = visits[0]
    fits = [f for f in options if f["diagnostics"]["K"]["depth"] > 0]
    if not fits:
        return dict(sector=int(earliest["sector"]), bits=0.0, per_mb=0.0)
    times, errors = first[1], first[3]
    span = times[-1] - times[0]
    center = (times[0] + times[-1]) / 2
    if first[0] != "K" or span <= 0 or times[-1] >= earliest["start"]:
        raise ValueError("Need a primary baseline before every visit")
    noise = max(0.001, 3 * float(np.median(errors)))
    lead = fits[0]
    # Keep close aliases that diverge by half an event across the primary span.
    rival = next(
        (
            f
            for f in fits[1:]
            if abs(f["period"] / lead["period"] - 1) * span >= 0.5 * lead["duration"]
        ),
        None,
    )
    best = None
    for v in visits:
        if v["bytes"] > earliest["bytes"]:
            continue
        bits = round(_forecast(v, center, span, noise, lead, rival), 10)
        rate = round(bits * 1_000_000 / v["bytes"], 10)
        if best is None or rate > best["per_mb"]:
            best = dict(sector=int(v["sector"]), bits=bits, per_mb=rate)
    return best
