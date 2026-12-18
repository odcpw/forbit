"""Research-only comparison of clocks shared across independently reduced bands.

Input flux is fractional relative to a local baseline. All times must use
one common clock. Scores rank candidates and have no false-alarm meaning.
"""

from dataclasses import dataclass
import numpy as np
from scipy.special import log_ndtr

DURATIONS = (0.10, 0.18, 0.30)
DRIFTS = (0.0, -0.04, 0.04)  # accumulated days across 1,400 days


@dataclass
class Series:
    name: str
    t: np.ndarray
    y: np.ndarray
    w: np.ndarray
    segment: np.ndarray
    centroid: tuple


def prepare(curve):
    name, t, y, e, segment, dx, dy = curve
    if (
        not len(t)
        or not np.isfinite(t + y + e).all()
        or (e <= 0).any()
        or (np.diff(t) <= 0).any()
        or (dx is None) != (dy is None)
    ):
        raise ValueError("Invalid time series")
    centers, group = np.unique(segment, return_inverse=True)
    residual = np.empty_like(y, dtype=float)
    weight = np.empty_like(y, dtype=float)
    for i in range(len(centers)):
        mask = group == i
        values = y[mask] - np.median(y[mask])
        scatter = 1.4826 * np.median(abs(values))
        scale = np.maximum(e[mask], scatter)
        residual[mask] = np.clip(values, -15 * scale, 15 * scale)
        # Limit the weight of rapid sampling in correlated data. This
        # approximation cannot model all forms of time-correlated noise.
        dt = np.diff(t[mask])
        weight[mask] = (min(1.0, np.median(dt) / 0.032) if len(dt) else 1.0) / scale**2
    centroid = () if dx is None else (np.asarray(dx), np.asarray(dy))
    if any(v.shape != t.shape or not np.isfinite(v).all() for v in centroid):
        raise ValueError("Invalid centroid")
    return Series(name, t, residual, weight, segment, centroid)


def fold(a, p, n):
    phase = np.remainder(a.t, p)
    bins = np.minimum((phase * (n / p)).astype(int), n - 1)

    def prefix(y):
        v = np.bincount(bins, y, minlength=n)
        return np.cumsum(np.r_[0.0, v, v])

    return prefix(a.w), prefix(a.y * a.w)


def contrast(sums, n, width):
    # The central interval begins at bin i. Adjacent equal-width intervals
    # estimate the local background independently for each instrument.
    w, f = [s[width : width + n] - s[:n] for s in sums]
    outside = np.roll(w, width) + np.roll(w, -width)
    side = np.roll(f, width) + np.roll(f, -width)
    valid = (w > 1.0) & (outside > 1.0)
    precision = np.where(valid, w * outside / np.maximum(w + outside, 1.0), 0.0)
    depth = np.where(
        valid, side / np.maximum(outside, 1.0) - f / np.maximum(w, 1.0), 0.0
    )
    return depth, precision


def evidence(depth, precision):
    # Integral of normal likelihood ratio against a half-normal depth prior.
    # Each instrument can see a different depth. Missing coverage adds zero.
    r = 0.01**2 * precision
    z = depth * np.sqrt(precision * r / (1 + r))
    return 0.5 * (z * z - np.log1p(r)) + np.log(2.0) + log_ndtr(z)


def clocks(first, second, periods):
    """Two independent maxima per proposed period, then a common diagnostic stage."""
    results = [[], []]
    for nominal in dict.fromkeys(map(float, periods)):
        if not np.isfinite(nominal) or not 0.4 <= nominal <= 2000:
            continue
        best = [None, None]
        for drift in DRIFTS:
            p = nominal * (1 + drift / 1400)
            n = max(60, int(np.ceil(p / 0.018)))
            k, t = fold(first, p, n), fold(second, p, n) if second is not None else None
            for duration in DURATIONS:
                width = max(1, round(duration * n / p))
                if width * 5 > n:
                    continue
                dk, ik = contrast(k, n, width)
                single = evidence(dk, ik)
                if t is not None:
                    dt, it = contrast(t, n, width)
                    pair = single + evidence(dt, it)
                for which, values in enumerate(
                    (single, pair) if t is not None else (single,)
                ):
                    # Require at least weak first-instrument support. No minimum
                    # second-band S/N and no credit for an unsampled window.
                    v = np.where(dk * np.sqrt(ik) >= 2, values, -np.inf)
                    i = int(v.argmax())
                    score = float(v[i]) - np.log(
                        n / width * len(DRIFTS) * len(DURATIONS)
                    )
                    if np.isfinite(score) and (
                        best[which] is None or score > best[which]["fit"]
                    ):
                        best[which] = dict(
                            nominal=nominal,
                            period=p,
                            epoch=(i + width / 2) * p / n,
                            duration=width * p / n,
                            fit=float(score),
                        )
        for group, trial in zip(results, best):
            if trial:
                group.append(trial)
    return results


def phases(a, fit):
    p = fit["period"]
    cycles = np.rint((a.t - fit["epoch"]) / p).astype(np.int64)
    return cycles, (a.t - fit["epoch"] - cycles * p) / fit["duration"]


def window(a, x, mask=None):
    inside = abs(x) < 0.5
    side = (abs(x) >= 0.5) & (abs(x) < 1.5)
    if mask is not None:
        inside &= mask
        side &= mask
    w, v = a.w[inside], a.w[side]
    if len(w) < 2 or len(v) < 2:
        return 0.0, 0.0
    depth = np.dot(a.y[side], v) / v.sum() - np.dot(a.y[inside], w) / w.sum()
    return float(depth), float(1 / (1 / w.sum() + 1 / v.sum()))


def diagnostics(a, fit):
    """Contrasts against alternating depths, a second eclipse and an offset source."""
    cycles, x = phases(a, fit)
    depth, info = window(a, x)
    inside = abs(x) < 0.5
    side = (abs(x) >= 0.5) & (abs(x) < 1.5)
    even = cycles % 2 == 0
    d1, i1 = window(a, x, even)
    d2, i2 = window(a, x, ~even)
    odd_even = abs(d1 - d2) * np.sqrt(i1 * i2 / (i1 + i2)) if i1 * i2 else None
    secondary, si = window(a, abs(x) - fit["period"] / (2 * fit["duration"]))
    offset = None
    if a.centroid and inside.sum() >= 2 and side.sum() >= 2:
        scale = np.sqrt(1 / inside.sum() + 1 / side.sum())
        offset = float(
            np.linalg.norm(
                [(v[inside].mean() - v[side].mean()) / scale for v in a.centroid]
            )
        )
    # Compare evidence carried by different cycles. A single outlying
    # event can otherwise earn the score of a coherent train.
    hits = np.unique(cycles[inside])
    contrib = -a.y[inside] * a.w[inside]
    if len(hits):
        mass = np.maximum(
            0, np.bincount(np.searchsorted(hits, cycles[inside]), contrib)
        )
        effective = float(mass.sum() ** 2 / (mass @ mass)) if mass.sum() > 0 else 0.0
    else:
        effective = 0.0
    return dict(
        depth=depth,
        information=info,
        z=float(depth * np.sqrt(info)),
        alternating=None if odd_even is None else float(odd_even),
        opposite=float(secondary * np.sqrt(si)) if si else None,
        centroid=offset,
        cycles=len(hits),
        effective=effective,
    )


def assess(fit, curves):
    stats = {a.name: diagnostics(a, fit) for a in curves}
    first = stats["K"]
    alternatives = []

    def compare(label, value, limit):
        if value is not None and value > limit:
            alternatives.append(label)

    for s in stats.values():
        compare("offset source", s["centroid"], 5.0)
        compare("unequal alternating events", s["alternating"], 5.0)
        compare("secondary eclipse", s["opposite"], 5.0)
    if first["effective"] < 1.6:
        alternatives.append("isolated or concentrated event")
    if "T" in stats:
        other = stats["T"]
        # A factor-four dilution allowance for a different aperture/band.
        # Zero sensitivity carries no penalty. Flag only a precise disagreement.
        if first["information"] and other["information"]:
            deficit = (first["depth"] / 4 - other["depth"]) / np.sqrt(
                1 / other["information"] + 1 / (16 * first["information"])
            )
            compare("one instrument or strong dilution", deficit, 4.0)
    if fit["fit"] <= 0:
        alternatives.append("noise competitive")
    # Do not award a review slot to a clock with a strong simpler alternative.
    # These are fixed research vetoes. A flagged clock remains in the record.
    return dict(**fit, diagnostics=stats, alternatives=sorted(set(alternatives)))


def compare(curves, periods):
    if [c[0] for c in curves] not in (["K"], ["K", "T"]):
        raise ValueError("Expected one Kepler and at most one aligned TESS timeline")
    data = list(map(prepare, curves))
    choices = clocks(data[0], data[1] if len(data) == 2 else None, periods)
    result = []
    for i, group in enumerate(choices[: len(data)]):
        tested = [assess(c, data[: i + 1]) for c in group]
        result.append(
            sorted(tested, key=lambda c: (bool(c["alternatives"]), -c["fit"]))
        )
    return result


def prediction(choices):
    if not choices or choices[0]["alternatives"]:
        return [None, 0.0]
    return [float(choices[0]["period"]), float(choices[0]["fit"])]
