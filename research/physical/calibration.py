"""Conditional correctness of the selected review in a filled four-host queue."""

import math
import numpy as np
from scipy.special import logsumexp
from scipy.stats import beta

BINS = 4
SHRINK = 16
FRACTIONS = np.array([1 / 16, 1 / 8, 1 / 4, 1 / 2, 3 / 4])


def _vector(values):
    x = np.asarray(values, dtype=float)
    if x.ndim != 1 or not np.isfinite(x).all():
        raise ValueError("Expected one finite scalar per filled queue")
    return x


def _sample(scores, labels):
    x, y = _vector(scores), _vector(labels)
    if x.shape != y.shape or not np.isin(y, [0, 1]).all():
        raise ValueError("Each selected score needs exactly one binary outcome")
    return x, y


def _pool(successes, sizes):
    """Maximize the augmented binomial likelihood subject to monotonicity."""
    blocks = []
    for k, n in zip(successes, sizes, strict=True):
        blocks.append((k, n, 1))
        while len(blocks) > 1:
            a, b, i = blocks[-2]
            c, d, j = blocks[-1]
            if a / b <= c / d:
                break
            blocks[-2:] = [(a + c, b + d, i + j)]
    return [float(k / n) for k, n, width in blocks for _ in range(width)]


def fit(scores, labels):
    """Use winners from disjoint training queues. No estimates from test labels."""
    x, y = _sample(scores, labels)
    if not len(y):
        raise ValueError("Empty training sample")
    k, n = int(y.sum()), len(y)
    # Keep losses finite even for a degenerate sample, which cannot pass.
    reference = k / n if 0 < k < n else (k + 0.5) / (n + 1)
    edges = np.quantile(x, [0.25, 0.50, 0.75], method="inverted_cdf")
    group = np.searchsorted(edges, x, side="left")
    sizes = np.bincount(group, minlength=BINS)
    hits = np.bincount(group, weights=y, minlength=BINS)
    return {
        "training_size": n,
        "training_correct": k,
        "training_bins": sizes.tolist(),
        "reference": reference,
        "edges": edges.tolist(),
        "probabilities": _pool(hits + SHRINK * reference, sizes + SHRINK),
    }


def predict(model, scores):
    x = _vector(scores)
    group = np.searchsorted(model["edges"], x, side="left")
    return np.asarray(model["probabilities"])[group]


def _lower(difference, a, b):
    """Invert a mixture of nonnegative bets for a 97.5% lower mean bound."""
    left, right = a, b
    for _ in range(48):
        m = (left + right) / 2
        if not left < m < right:
            break
        factors = 1 - FRACTIONS + ((difference - a) / (m - a))[:, None] * FRACTIONS
        log_capital = logsumexp(np.log(factors).sum(axis=0)) - math.log(len(FRACTIONS))
        if log_capital >= math.log(40):
            left = m
        else:
            right = m
    return float(left)


def _loss(model, p, y, loss):
    """Bound paired gains using all possible model outputs, including unseen bins."""
    baseline = model["reference"]
    new, old = loss(p, y), loss(baseline, y)
    truth = np.array([[0], [1]])
    support = loss(baseline, truth) - loss(np.array(model["probabilities"]), truth)
    a, b = float(support.min()), float(support.max())
    delta = old - new
    return {
        "model": float(new.mean()),
        "reference": float(old.mean()),
        "gain": float(delta.mean()),
        "gain_interval_95": [_lower(delta, a, b), -_lower(-delta, -b, -a)],
    }


def _reliability(y, probability):
    n, k = len(y), int(y.sum())
    tail = 0.025 / BINS
    left = float(beta.ppf(tail, k, n - k + 1)) if k else 0.0
    right = float(beta.isf(tail, k + 1, n - k)) if k < n else 1.0
    return {
        "filled": n,
        "correct": k,
        "forecast": probability,
        "observed": k / n if n else None,
        "simultaneous_95": [left, right],
    }


def evaluate(model, scores, labels):
    """Evaluate one independent cohort. Empty queues never enter this calibration."""
    x, y = _sample(scores, labels)
    group = np.searchsorted(model["edges"], x, side="left")
    bins = [
        _reliability(y[group == j], p) for j, p in enumerate(model["probabilities"])
    ]
    k, n = model["training_correct"], model["training_size"]
    gates = {
        "training_support": n >= 200
        and min(k, n - k) >= 20
        and min(model["training_bins"]) >= 40,
        "evaluation_support": all(r["filled"] >= 50 for r in bins),
        "simultaneous_bin_accuracy": all(
            abs(r["forecast"] - limit) <= 0.15
            for r in bins
            for limit in r["simultaneous_95"]
        ),
    }
    ece = brier = log_loss = skill = None
    if len(y):
        p = predict(model, x)
        ece = sum(abs(r["correct"] - r["filled"] * r["forecast"]) for r in bins) / len(
            y
        )
        brier = _loss(model, p, y, lambda q, outcome: (q - outcome) ** 2)
        log_loss = _loss(
            model, p, y, lambda q, outcome: -np.log(np.where(outcome, q, 1 - q))
        )
        skill = 1 - brier["model"] / brier["reference"]
    gates["weighted_gap"] = ece is not None and ece <= 0.05
    for name, result in (("brier", brier), ("log_loss", log_loss)):
        gates[name + "_gain"] = result is not None and result["gain_interval_95"][0] > 0
    return {
        "filled": len(y),
        "bins": bins,
        "ece": ece,
        "brier": brier,
        "brier_skill": skill,
        "log_loss": log_loss,
        "gates": gates,
        "pass": all(gates.values()),
    }
