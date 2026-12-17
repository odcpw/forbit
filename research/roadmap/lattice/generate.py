"""Propose one repeat of an early eclipse train. See Generation.md."""

import sys
from pathlib import Path

import numpy as np
from scipy.special import ndtri

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "competing"))
import selector


def _scan(step, day, quarter, se, y):
    """Fold sufficient statistics over all integer moduli, including negative cycles."""
    mod = np.arange(2, 65)
    mod = mod[(60 <= step * mod) & (step * mod <= 300)]
    if not len(mod) or np.ptp(day) <= 0:
        return None

    j = np.rint(day / step).astype(int)
    size = mod.sum()
    offsets = mod.cumsum() - mod
    cells = (offsets[:, None] + j % mod[:, None]).ravel()

    def fold(a):
        return np.bincount(cells, np.tile(a, len(mod)), minlength=size)

    # Each event contributes to one cell per modulus. Gaps contribute nothing.
    _, q, totals = np.unique(quarter, return_inverse=True, return_counts=True)
    blocks = np.bincount(
        cells * len(totals) + np.tile(q, len(mod)), minlength=size * len(totals)
    ).reshape(size, -1)
    count = blocks.sum(axis=1)
    keep = np.minimum(count, len(j) - count) >= 3
    keep &= (blocks > 0).sum(axis=1) >= 2
    keep &= (blocks < totals).sum(axis=1) >= 2
    if not keep.any():
        return None

    segments = min(int(np.ptp(day) / 90), (len(j) - count[keep].max()) // 3)
    x = segments * (day - day.min()) / np.ptp(day)
    w = 1 / se
    basis = w[:, None] * np.maximum(0, 1 - abs(x[:, None] - np.arange(segments + 1)))
    u, s, _ = np.linalg.svd(basis, full_matrices=False)
    u = u[:, s > 1e-10 * s[0]]
    slack = 1 - (u * u).sum(axis=1)
    if np.min(slack) <= 1e-8:
        return None  # Removing a single event can destroy the drift fit.

    # For mask matrix M and W = diag(w), compute M' W U without building M.
    projection = np.column_stack([fold(w * column) for column in u.T])
    energy = fold(w * w)
    info = energy - (projection * projection).sum(axis=1)
    keep &= info > 1e-4 * energy
    if not keep.any():
        return None

    n = np.repeat(mod, mod)[keep]
    r = (np.arange(size) - np.repeat(offsets, mod))[keep]
    norm = np.sqrt(info[keep])
    projection = projection[keep]

    def direction(i):
        raw = w * (j % n[i] == r[i])
        return (raw - u @ projection[i]) / norm[i]

    data = np.column_stack((y, np.clip(y, -3, 3)))
    residual = data - u @ (u.T @ data)
    z = np.column_stack([fold(w * col)[keep] / norm for col in residual.T])
    if not np.isfinite(z).all():
        return None

    # A deletion-stable score cannot exceed either full score. Descending
    # bounds let us find its exact maximizer without a dense event-by-mask fit.
    upper = z.min(axis=1)
    best = -np.inf
    winner = None
    tied = False
    adjusted = residual / slack[:, None]
    for i in np.argsort(-upper):
        if upper[i] < best:
            break
        loss = np.maximum(0, (direction(i)[:, None] * adjusted).max(axis=0))
        score = np.min(z[i] - loss)
        if score > best:
            winner, best, tied = i, score, False
        elif score == best:
            tied = True
    if winner is None or not np.isfinite(best):
        return None

    # Radius of the largest ball in clipped event space preserving this
    # single-clock ranking. Observationally identical aliases force a tie.
    gap = None
    if len(n) > 1:
        rho = fold(w * direction(winner))[keep] / norm
        other = np.arange(len(n)) != winner
        distance = np.sqrt(np.maximum(0, 2 - 2 * rho[other]))
        gap = 0.0
        if np.min(distance) > 1e-5:
            gap = float(np.min((z[winner, 1] - z[other, 1]) / distance))

    return {
        "n": int(n[winner]),
        "residue": int(r[winner]),
        "masks": len(n),
        "max_score": float(best),
        "threshold": max(3.0, float(-ndtri(0.05 / len(n)))),
        "alias_gap": gap,
        "tied": tied,
    }


def propose(t, depth, q, trials, cone):
    """Accept only early quarter data. None keeps the frozen cone choice."""
    if np.any(q > 11):
        raise ValueError("late data cannot enter lattice generation")
    info = {
        "step": None,
        "n": None,
        "residue": None,
        "masks": 0,
        "max_score": None,
        "threshold": None,
        "alias_gap": None,
        "tied": False,
    }

    def retain(reason):
        return None, {**info, "reason": reason}

    if len(t) < 3000:
        return retain("coverage")
    peak = max(trials, key=lambda trial: trial["snr"])
    events = selector._events(t, depth, q, peak)
    if events is None:
        return retain("unsupported_train")
    step, day, quarter, _, _ = events
    info["step"] = float(step)
    incumbent = selector._mask(trials[cone], peak, t, step, day, quarter)
    if incumbent is None:
        return retain("unsupported_incumbent")
    try:
        result = _scan(*events)
    except np.linalg.LinAlgError:
        return retain("singular")
    if result is None:
        return retain("unsupported_design")
    info.update(result)
    if info["max_score"] < info["threshold"]:
        return retain("weak")
    if info["tied"] or (info["alias_gap"] is not None and info["alias_gap"] <= 0.5):
        return retain("ambiguous")
    n, r = info["n"], info["residue"]
    if np.array_equal(np.rint(day / step).astype(int) % n == r, incumbent):
        return retain("same_events")
    return {
        "period": float(n * step),
        "epoch": float(peak["epoch"] + r * step),
        "duration": float(peak["duration"]),
    }, {**info, "reason": "propose"}
