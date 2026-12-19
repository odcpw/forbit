"""K-only clock proposals from harmonics and widely separated individual events."""

from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint"))
import clocks

LOW, HIGH = 0.8, 90.0


def _events(k):
    """Measure local losses with finite-exposure overlap, including across gaps."""
    t, w = k.t, k.w
    dt = np.diff(t)
    cadence = np.median(dt)
    half = 0.5 * np.minimum(np.minimum(np.r_[dt[0], dt], np.r_[dt, dt[-1]]), cadence)
    start, end = t - half, t + half
    best = np.zeros_like(t, dtype=float)
    sw, sy = np.r_[0.0, w.cumsum()], np.r_[0.0, (w * k.y).cumsum()]
    for duration in clocks.DURATIONS:
        edge = t + duration * np.array([-1.5, -0.5, 0.5, 1.5])[:, None]
        j = np.searchsorted(end, edge)
        index = np.minimum(j, len(t) - 1)
        part = np.clip((edge - start[index]) / (2 * half[index]), 0.0, 1.0)
        part[j == len(t)] = 0.0
        a, b, c = np.diff(sw[j] + part * w[index], axis=0)
        x, y, z = np.diff(sy[j] + part * w[index] * k.y[index], axis=0)
        mask = (np.diff(j, axis=0) >= 2).all(axis=0) & (
            np.minimum(np.minimum(a, b), c) > 0
        )
        a, b, c = a[mask], b[mask], c[mask]
        signal = 0.5 * (x[mask] / a + z[mask] / c) - y[mask] / b
        sn = signal / np.sqrt(0.25 / a + 1 / b + 0.25 / c)
        best[mask] = np.maximum(best[mask], sn)
    peaks = []
    for _ in range(10):
        i = int(best.argmax())
        if best[i] < 2.5:
            break
        peaks.append((t[i], best[i]))
        best[abs(t - t[i]) < 0.40] = 0
    return peaks


def _blind(k):
    """Vote on integer cycle counts using at least one event outside each pair."""
    peaks = _events(k)
    if len(peaks) < 3:
        return []
    t, z = np.array(peaks).T
    votes = []
    exposure = len(k.t) * np.median(np.diff(k.t))
    for i, j in zip(*np.triu_indices(min(len(t), 5), 1)):
        delta = abs(t[i] - t[j])
        if delta < 0.20 * (k.t[-1] - k.t[0]):
            continue
        n = np.arange(np.ceil(delta / HIGH), np.floor(delta / LOW) + 1)
        if not len(n):
            continue
        p = delta / n
        x = (t - t[i])[:, None] * (n / delta)
        residual = abs(x - np.rint(x)) * p
        # Triangular timing agreement, centered at zero for a random phase.
        evidence = np.maximum(0, 1 - residual / 0.10) - 0.10 / p
        evidence[[i, j]] = 0
        support = np.minimum(z, 6.0) @ evidence
        # Also retain a clock that discounts many predicted but unvoted events.
        occupancy = np.maximum(1.0, exposure / (p * len(t)))
        for m in (support.argmax(), (support / np.sqrt(occupancy)).argmax()):
            if support[m] > 1.0:
                votes.append((float(support[m]), float(p[m])))
    return [p for _, p in sorted(votes, reverse=True)]


def _fold(k, periods, threshold):
    """Fast proposal screen. Each period has its own circular phase histogram."""
    n = np.ceil(periods / 0.025).astype(int)
    offset = np.cumsum(n) - n
    count = int(n.sum())
    u = (k.t - k.t[0])[None, :] * (1 / periods[:, None])
    bins = ((u - np.floor(u)) * n[:, None]).astype(int)
    bins += offset[:, None]

    def folded(weights):
        return np.bincount(bins.ravel(), np.tile(weights, len(n)), minlength=count)

    w, f = folded(k.w), folded(k.w * k.y)
    # Two extra copies of each period permit a symmetric box anywhere.
    index = np.arange(count * 3)
    groups = np.repeat(np.arange(len(n)), 3 * n)
    take = offset[groups] + (index - 3 * offset[groups]) % n[groups]
    cw, cf = np.r_[0.0, np.cumsum(w[take])], np.r_[0.0, np.cumsum(f[take])]
    g = np.repeat(np.arange(len(n)), n)
    start = np.arange(count) + 2 * offset[g] + n[g]
    best = np.zeros(count)
    lengths = np.zeros(count, dtype=int)
    for duration in clocks.DURATIONS:
        width = np.rint(duration * n / periods).astype(int)
        h = width[g]
        a, b, c, d = start - h, start, start + h, start + 2 * h
        inside = cw[c] - cw[b]
        outside = cw[d] - cw[a] - inside
        loss = cf[b] - cf[c]
        good = (inside > 1) & (outside > 1) & (5 * h <= n[g])
        den = np.sqrt(np.maximum(1, inside * outside * (inside + outside)))
        sn = (outside * loss + inside * (cf[d] - cf[a] + loss)) / den
        improved = good & (sn > best)
        lengths[improved] = h[improved]
        best[improved] = sn[improved]
    scores = np.maximum.reduceat(best, offset)
    # Hold the chosen template and normalizer fixed. Remove the cycle
    # contributing most evidence, including both side levels.
    for i in np.flatnonzero(scores >= threshold):
        lo = offset[i]
        start_bin = int(best[lo : lo + n[i]].argmax())
        h = lengths[lo + start_bin]
        r = (bins[i] - lo - start_bin + h) % n[i]
        center = (r >= h) & (r < 2 * h)
        flanks = (r < 3 * h) & ~center
        w1 = k.w[center].sum()
        w2 = k.w[flanks].sum()
        cycle = np.floor(u[i]).astype(int) + (bins[i] - lo - start_bin + h) // n[i]
        weights = k.w * k.y * (flanks / w2 - center / w1) * np.sqrt(w1 * w2 / (w1 + w2))
        mass = np.bincount(cycle - cycle.min(), weights)
        if scores[i] - mass.max() < 2.5:
            scores[i] = 0.0
    return scores


def augment(first, bank):
    """Return the complete period bank, followed by at most three new proposals."""
    original = list(map(float, bank))
    if first[0] != "K":
        raise ValueError("expected primary photometry")
    if len(first[1]) < 80:
        return original
    k = clocks.prepare(first)
    span = k.t[-1] - k.t[0]
    if span < 10:
        return original
    pool = []
    known = [p for p in original if np.isfinite(p) and p > 0]

    def add(p, threshold):
        if LOW <= p <= HIGH and all(abs(p / q - 1) * span > 0.055 for q in known):
            pool.append((p, threshold))
            known.append(p)

    for p in original[:8]:
        for factor in (0.5, 2.0, 1 / 3, 3.0):
            add(p * factor, 5.0)
        for shift in (-0.12, 0.12, -0.24, 0.24, -0.48, 0.48):
            add(p * (1 + shift / span), 5.5)
    for p in _blind(k):
        add(p, 6.0)
    if not pool:
        return original
    p, threshold = np.array(pool).T
    scores = _fold(k, p, threshold)
    extra = []
    for i in np.argsort(-scores, kind="stable"):
        if scores[i] >= threshold[i] and all(
            abs(p[i] / q - 1) * span > 0.15 for q in extra
        ):
            extra.append(float(p[i]))
            if len(extra) == 3:
                break
    return original + extra
