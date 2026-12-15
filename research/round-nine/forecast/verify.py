"""Check the frozen forecast on deterministic simulated observations only."""

import sys
from itertools import pairwise
from pathlib import Path

import numpy as np
from scipy.linalg import null_space
from scipy.special import logsumexp
from scipy.stats import multivariate_t

sys.path.insert(0, str(Path(__file__).resolve().parent))
import predict as method


def raw(t, y):
    # Work in original coordinates. Eliminate local drifts by an arbitrary
    # orthonormal complement and retain dense, non-diagonal covariance.
    label = [0]
    for prev, val in pairwise(t):
        label.append(
            label[-1] + int(val - prev > 0.15 or int(prev / 1.5) != int(val / 1.5))
        )
    label = np.array(label)
    block = np.unique(label)[:, None] == label
    q = null_space(np.vstack([block, block * t]))
    c = np.exp(-np.abs(t[:, None] - t) / 0.03) * (label[:, None] == label)
    return q.T, q.T @ (-y), q.T @ c @ q


def density(train, future, x, z):
    # Explicit conditional Student law via the Schur complement for held-out data.
    a, y, c = train
    b, v, w = future
    r = 32 * a @ x
    s = 32 * b @ z
    cov = c + r @ r.T
    cross = s @ r.T
    gain = np.linalg.solve(cov, cross.T).T
    error = w + s @ s.T - gain @ cross.T
    scale = 2.0e-6 + y @ np.linalg.solve(cov, y)
    early = multivariate_t.logpdf(y, shape=5.0e-7 * cov, df=4)
    late = multivariate_t.logpdf(
        v, loc=gain @ y, shape=scale * error / (4 + len(y)), df=4 + len(y)
    )
    return early, late


def dense(rng):
    t = np.arange(0, 3.2, 0.051)
    u = np.arange(3.31, 5.93, 0.057)
    t = np.delete(t, [15, 16, 17, 18, 19])
    u = np.delete(u, [25, 26, 27])
    c = np.array([[1.17, 0.35, 0.18], [1.57, 0.86, 0.13]])
    y = rng.normal(0, 0.003, len(t))
    v = rng.normal(0, 0.003, len(u))
    y[::7] -= 0.012
    train, future = raw(t, y), raw(u, v)
    banks = [method._cloud(t, x) for x in c]
    x = method._bases(t, banks * 2)
    z = method._bases(u, banks * 2)
    _, null = density(train, future, np.zeros((len(t), 0)), np.zeros((len(u), 0)))
    forecast, _, _ = method.scores(t, y, u, v, c)
    scores = {key: [] for key in ("pair", "once_a", "lost_a")}
    evidence = []
    for i, (p, h, _) in enumerate(banks[0]):
        k = np.rint((u - h) / p)
        ids = np.unique(k[z[i] != 0])
        events = [z[i] * (k == j) for j in ids] or [np.zeros_like(u)]
        for j in range(len(banks[1])):
            index = [i, len(banks[0]) + j]
            shape = x[index].T
            late = z[index].T.copy()
            fit, score = density(train, future, shape, late)
            evidence.append(fit)
            scores["pair"].append(fit + score)
            late[:, 0] = 0
            scores["lost_a"].append(fit + density(train, future, shape, late)[1])
            by_event = []
            for event in events:
                late[:, 0] = event
                by_event.append(density(train, future, shape, late)[1])
            scores["once_a"].append(fit + logsumexp(by_event) - np.log(len(by_event)))
    return max(
        abs(logsumexp(arr) - logsumexp(evidence) - null - forecast[key])
        for key, arr in scores.items()
    )


def scenarios(rng):
    step = 1560 / 86400
    t = np.arange(0.0, 78, step)
    pair = np.array([[2.8, 0.30, 0.11], [5.65, 0.90, 0.09]])

    def plant(clock):
        p, h, w = clock
        # Independent exposure quadrature with a different ingress fraction.
        x = t[:, None] + step * ((np.arange(100) + 0.5) / 100 - 0.5)
        return np.clip(
            (w / 2 - np.abs((x - h + p / 2) % p - p / 2)) / (0.20 * w), 0, 1
        ).mean(axis=1)

    first, second = map(plant, pair)
    y = rng.normal(0, 0.0009, len(t)) - 0.019 * first
    split = t < 51
    early = y[split] - 0.005 * second[split]
    modes = []
    out = {}
    for name, scale, held in [
        ("pair", 1, ~split),
        ("gone", 0, ~split),
        ("once", (t < 56.65), ~split),
        ("missing", 1, (~split) & (second == 0)),
    ]:
        late = (y - 0.005 * second * scale)[held]
        args = t[split], early, t[held], late, pair
        out[name] = method.predict(*args)
        modes.append(method.scores(*args)[1])
    if not all(np.array_equal(modes[0], x) for x in modes[1:]):
        raise ValueError("future changed the training mode")
    if out != {"pair": True, "gone": False, "once": False, "missing": False}:
        raise ValueError(out)


if __name__ == "__main__":
    rng = np.random.default_rng(673)
    error = dense(rng)
    print(f"Worst dense predictive log-ratio discrepancy {error:.3g}")
    if not error < 1.0e-5:
        raise ValueError("conditional density mismatch")
    scenarios(rng)
    print(
        "Recovered the repeating pair. Withheld on disappearance, isolated dip and gap."
    )
