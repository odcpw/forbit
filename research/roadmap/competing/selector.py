"""Training-only comparison of competing multiples of one shorter eclipse."""

import sys
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint17"))
import model


def _events(t, depth, q, winner):
    """Fix the event lattice once. Project out local lines and timing derivatives."""
    p, epoch, width = winner["period"], winner["epoch"], winner["duration"]
    n = model._choose(t, depth, q, p, epoch, width)
    noise = model._noise(t, depth, q)
    if n is None or noise is None:
        return None
    scene = model.Events(t, depth, q, p, epoch, width, n)
    if np.count_nonzero(~scene.anchor) < 3:
        return None
    h, tangent = model._profile(scene.x, scene.exposure, *scene.shape())
    h, tangent = scene.detrend(h), scene.detrend(tangent)
    tt = scene.total(tangent**2)
    beta = np.divide(
        scene.total(tangent * h), tt, out=np.zeros_like(tt), where=tt > 1e-12
    )
    h -= tangent * beta[scene.idx]
    energy = scene.total(h**2)
    keep = energy > 0.3
    ref = ~scene.anchor[keep]
    if min(ref.sum(), (~ref).sum()) < 3:
        return None
    loss = scene.total(h * scene.y)[keep] / energy[keep]
    sigma = noise / np.sqrt(energy[keep])
    base = np.median(loss[ref])
    typical = np.median(loss[~ref])
    scale = max(np.median(sigma[ref]), model._mad(loss[ref]))
    if not (
        0.35 * typical <= base <= 1.8 * typical
        and base >= 6 * scale
        and np.mean(loss[ref] > 0.25 * typical) >= 2 / 3
    ):
        return None
    # A single shared noise scale, independent of the current candidate.
    jitter = max(0, model._mad(loss) ** 2 - np.median(sigma**2))
    se = np.sqrt(sigma**2 + jitter)
    mid = np.median(loss)
    y = (loss - mid) / se
    return (p / n, scene.day[keep], scene.quarter[keep], se, y)


def _mask(trial, winner, t, step, day, quarter):
    """Associate the entire proposed long train with a single congruence class."""
    p, epoch = trial["period"], trial["epoch"]
    n = round(p / step)
    if not 2 <= n <= 64 or step < 4 * trial["duration"]:
        return None
    residue = round((epoch - winner["epoch"]) / step)
    shift = epoch - winner["epoch"] - residue * step
    for end in (t[0], t[-1]):
        j = round((end - epoch) / p)
        if abs(shift + j * (p - n * step)) > 0.5 * max(
            trial["duration"], winner["duration"]
        ):
            return None
    mask = (np.rint(day / step).astype(int) - residue) % n == 0
    if any(
        np.count_nonzero(a) < 3 or len(np.unique(quarter[a])) < 2 for a in (mask, ~mask)
    ):
        return None
    return mask


def _witness(u, others):
    """Best unit contrast with nonpositive response to all rival mixtures."""
    if not others.shape[1]:
        return None
    try:
        coefficient, _ = nnls(others, u)
    except (RuntimeError, np.linalg.LinAlgError):
        return None
    fit = others @ coefficient
    gap = u - fit
    norm = np.linalg.norm(gap)
    if not np.isfinite(norm) or norm <= 1e-4:
        return None
    witness = gap / norm
    # Validate polar feasibility and orthogonality before trusting a small gap.
    if np.max(others.T @ witness) > 1e-8 or abs(fit @ witness) > 1e-8:
        return None
    return witness


def _scores(day, se, y, masks):
    """Project all masks off the same drift. Compare each with all its rivals."""
    if len(masks) < 2 or not len(day) or np.ptp(day) <= 0:
        return None
    segments = min(
        int(np.ptp(day) / 90), (len(day) - max(np.sum(a) for a in masks)) // 3
    )
    u = segments * (day - day.min()) / np.ptp(day)
    basis = (
        np.maximum(0.0, 1.0 - abs(u[:, None] - np.arange(segments + 1))) / se[:, None]
    )
    x = np.array(masks).T / se[:, None]
    try:
        residual = x - basis @ np.linalg.lstsq(basis, x, rcond=1e-10)[0]
    except np.linalg.LinAlgError:
        return None
    norm = np.linalg.norm(residual, axis=0)
    if not np.isfinite(norm).all() or np.any(norm <= 1e-4 * np.linalg.norm(x, axis=0)):
        return None
    unit = residual / norm
    data = np.column_stack([y, np.clip(y, -6, 6)])
    scores = []
    for i, u_i in enumerate(unit.T):
        contrast = _witness(u_i, np.delete(unit, i, axis=1))
        if contrast is None:
            return None
        # A switch requires marginal and conditional evidence in both versions.
        scores.append(min(np.min(u_i @ data), np.min(contrast @ data)))
    return scores


def choose(t, depth, q, trials):
    """Return one index and aligned signed scores. Unsupported cases retain BLS."""
    if np.any(q > 11):
        raise ValueError("late data cannot enter the competition")
    best = max(range(len(trials)), key=lambda j: trials[j]["snr"])
    scores = [None] * len(trials)
    if len(t) < 3000 or len(trials) < 2:
        return best, scores
    winner = trials[best]
    events = _events(t, depth, q, winner)
    if events is None:
        return best, scores
    step, day, quarter, se, y = events
    masks = {}
    for j, trial in enumerate(trials):
        m = _mask(trial, winner, t, step, day, quarter)
        if m is not None:
            masks[j] = m
    if best not in masks or len(masks) < 2:
        return best, scores
    values = _scores(day, se, y, list(masks.values()))
    if values is None or not np.all(np.isfinite(values)):
        return best, scores
    for i, value in zip(masks, values, strict=True):
        scores[i] = float(value)
    challenger = max(masks, key=lambda i: scores[i])
    if scores[challenger] >= 3 and all(
        scores[challenger] > scores[i] for i in masks if i != challenger
    ):
        return challenger, scores
    return best, scores
