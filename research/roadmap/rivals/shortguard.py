"""Check for another periodic train using only its separate eclipses."""

import sys
from itertools import pairwise
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint17"))
from model import _mad, _noise


def _centers(t, trial, n, candidates):
    """Triples of centers. Outer two share the incumbent phase but miss the rival."""
    p, w, h = (trial[k] for k in ("period", "duration", "epoch"))
    ms = np.asarray(candidates, dtype=int)
    # Search one full residue cycle for the smallest safe symmetric shift.
    cycle = np.arange(1, n + 1)
    residue = (ms[:, None] * cycle) % n
    safe = p * np.minimum(residue, n - residue) >= 2 * w * n * ms[:, None]
    shift = np.where(safe.any(axis=1), cycle[safe.argmax(axis=1)], 0)
    start = np.ceil((t[0] - h) * ms / p).astype(int)
    stop = np.floor((t[-1] - h) * ms / p).astype(int) + 1
    count = stop - start
    idx = np.repeat(np.arange(len(ms)), count)
    j = np.arange(count.sum()) + (start - (count.cumsum() - count))[idx]
    m = ms[idx]
    centers = h + p * j / m
    gap = p * shift[idx] / n
    remainder = j * n % m
    keep = (gap > 0) & (p * np.minimum(remainder, m - remainder) > 2 * w * m * n)
    keep &= (centers - gap - 1.5 * w > t[0]) & (centers + gap + 1.5 * w < t[-1])
    c, d = centers[keep], gap[keep]
    return m[keep], np.concatenate((c, c - d, c + d))


def _contrasts(t, depth, q, trial, n, candidates):
    m, centers = _centers(t, trial, n, candidates)
    a, b, d, e, f, g = [
        np.searchsorted(t, centers + x * trial["duration"])
        for x in (-1.35, -0.70, -0.55, 0.55, 0.70, 1.35)
    ]
    quarter = q[a].reshape(3, -1)
    ok = (np.minimum.reduce([b - a, e - d, g - f]) >= 2) & (q[a] == q[g - 1])
    keep = ok.reshape(3, -1).all(axis=0) & (np.ptp(quarter, axis=0) == 0)
    cumulative = np.r_[0.0, np.cumsum(depth)]

    def mean(i, j):
        return (cumulative[j] - cumulative[i]) / np.maximum(j - i, 1)

    # Multiplication by aperture width expresses the missing light per trial duration.
    raw = mean(d, e) - (mean(a, b) + mean(f, g)) / 2
    var = (
        1 / np.maximum(e - d, 1)
        + 0.25 / np.maximum(b - a, 1)
        + 0.25 / np.maximum(g - f, 1)
    )
    on, left, right = raw.reshape(3, -1)[:, keep]
    v, x, y = var.reshape(3, -1)[:, keep]
    return (
        m[keep],
        quarter[0, keep],
        1.1 * (on - (left + right) / 2),
        1.1 * np.sqrt(v + (x + y) / 4),
    )


def _best(t, depth, q, trial, n, candidates):
    noise = _noise(t, depth, q)
    if noise is None or not candidates:
        return None, 0
    m, quarters, values, sigma = _contrasts(t, depth, q, trial, n, candidates)
    if not len(m):
        return None, 0
    # Centers remain grouped by increasing divisor and then by time.
    bounds = np.r_[0, np.flatnonzero(np.diff(m)) + 1, len(m)]
    best, tested = None, 0
    for lo, hi in pairwise(bounds):
        if hi - lo < 6 or quarters[lo] == quarters[hi - 1]:
            continue
        tested += 1
        z = values[lo:hi]
        median = np.median(z)
        scale = max(_mad(z), noise * np.median(sigma[lo:hi]))
        score = float(np.sqrt(2 * len(z) / np.pi) * median / scale)
        if np.isfinite(score) and (best is None or score > best[0]):
            best = (score, int(m[lo]), z, quarters[lo:hi])
    return best, tested


def _material(best, extra):
    """The median must still explain substantial excess after any one quarter is omitted."""
    _, _, values, quarters = best
    return all(
        np.median(values[quarters != q]) >= 0.5 * extra for q in np.unique(quarters)
    )


def assess(t, depth, q, trial, fit):
    """Pick one disjoint rival early. Later data can only veto that explanation."""
    out = {
        "hold": False,
        "tested": 0,
        "divisor": 0,
        "early": 0.0,
        "late": 0.0,
        "replicated": False,
        "material": False,
    }
    n = fit["n"]
    candidates = [
        m
        for m in range(2, 129)
        if n % m and m % n and trial["period"] >= 4 * m * trial["duration"]
    ]
    early = q <= 11
    a, out["tested"] = _best(t[early], depth[early], q[early], trial, n, candidates)
    if a is None:
        return out
    out.update(early=a[0], divisor=a[1])
    if a[0] < 6 or np.mean(a[2] > 0) < 2 / 3:
        return out
    b, _ = _best(t[~early], depth[~early], q[~early], trial, n, [a[1]])
    if b is None:
        return out
    out["late"] = b[0]
    out["replicated"] = bool(b[0] >= 3 and np.mean(b[2] > 0) >= 2 / 3)
    out["material"] = _material(a, fit["early"]["extra"]) and _material(
        b, fit["late"]["extra"]
    )
    out["hold"] = out["replicated"] and out["material"]
    return out
