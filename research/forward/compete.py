"""Conditional narrow-dip comparison with an out-of-event waveform and cluster noise."""

from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "joint"), str(HERE.parent / "design")]
import clocks
import rivals

PRIOR = 0.01


def _contrast(k, lead):
    """Depth left over after broad modulation, plus conservative working variance."""
    period = lead["period"]
    phase = (k.t - lead["epoch"]) / period
    distance = np.abs(phase - np.rint(phase)) * period / lead["duration"]
    inside = distance < 0.5
    test = distance < 1.5
    if not np.any(inside) or not np.any(~test):
        return None
    _, group = np.unique(k.segment, return_inverse=True)
    count = int(group.max()) + 1

    def totals(v):
        return np.bincount(group, weights=v, minlength=count)

    def remove(x, w):
        weight = totals(w)
        return x - (totals(w * x) / np.where(weight > 0, weight, 1))[group]

    w = k.w * test
    u = remove(-inside.astype(float), w)
    info = totals(w * u**2)
    if np.count_nonzero(info > 0) < 4 or info.max() >= 0.8 * info.sum():
        return None

    # The event and both shoulders play no part in fitting the waveform.
    outside = k.w * ~test
    angle = 2 * np.pi * phase
    harmonics = [np.cos(angle), np.sin(angle), np.cos(2 * angle), np.sin(2 * angle)]
    z = [remove(column, outside) for column in harmonics]
    gram = np.stack([totals(outside * x * y) for x in z for y in z], axis=-1).reshape(
        count, 4, 4
    )
    rhs = np.stack([totals(outside * x * k.y) for x in z], axis=-1)
    # Fixed effect for each segment vanishes against the centered event vector.
    response = totals(w * u * k.y)
    coupling = np.stack([totals(w * u * x) for x in harmonics], axis=-1)

    def deletions(a):
        total = a.sum(axis=0, keepdims=True)
        return np.concatenate((total, total - a), axis=0)

    # First row uses all observations, following rows each omit a segment.
    precision = deletions(gram) + np.eye(4) / PRIOR**2
    beta = np.linalg.solve(precision, deletions(rhs)[..., None])[..., 0]
    effect = deletions(coupling)
    depth = (deletions(response) - np.sum(effect * beta, axis=1)) / deletions(info)
    gradient = effect[0] / info.sum()
    working = 1 / info.sum() + gradient @ np.linalg.solve(precision[0], gradient)
    jackknife = (count - 1) * np.var(depth[1:])
    return depth[0], max(working, jackknife)


def modulation(k, lead):
    result = _contrast(k, lead)
    if result is None:
        return 0.0
    depth, variance = result
    sigma = np.sqrt(variance)
    return -float(rivals.positive(depth / sigma, PRIOR / sigma))


def pair(first, later, options):
    """Preserve the host and period. Return full and binary-omitted scores."""
    lead = next((o for o in options if not o["alternatives"]), None)
    if lead is None:
        return None, None
    k = clocks.prepare(first)
    t = clocks.prepare(later) if later is not None and len(later[1]) else None
    if k.name != "K" or (
        t is not None and (t.name != "T" or np.any(t.segment != t.segment[0]))
    ):
        raise ValueError("Expected K and at most one T sector")
    terms = rivals.competing(k, t, lead, options, rivals.repeat(k, t, lead))
    terms["activity"] = np.log(0.08) + modulation(k, lead)

    def score():
        value = -float(logsumexp(np.minimum(list(terms.values()), 8.0)))
        if not np.isfinite(value):
            raise ValueError("Nonfinite physical rank")
        return [float(lead["period"]), round(value, 8)]

    full = score()
    del terms["binary"]
    return full, score()
