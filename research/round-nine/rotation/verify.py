"""Check the collapsed score against a dense Student model in the original time basis."""

import sys
from pathlib import Path

import numpy as np
from scipy.linalg import null_space
from scipy.special import logsumexp
from scipy.stats import multivariate_t

sys.path.insert(0, str(Path(__file__).resolve().parent))
import activity as a


def covariance(t, p, tau):
    # Independent cosine quadrature and linear interpolation of the knot covariance.
    lag = t[:, None] - t
    phase = np.arange(2048) * 2 * np.pi / 2048
    k = np.arange(1, 4)
    f = np.cos(phase[:, None] * k)
    w = np.mean(f * np.exp(np.cos(phase[:, None]) - 1), axis=0)
    w /= w.sum()
    wave = sum(
        c * np.cos(2 * np.pi * j * lag / p) * np.sinc(j * 1560 / (86400 * p)) ** 2
        for c, j in zip(w, k, strict=True)
    )
    if tau is None:
        return wave
    knots = np.linspace(t[0], t[-1], 9)
    m = np.array([np.interp(t, knots, v) for v in np.eye(9)])
    c = m.T @ np.exp(-np.abs(knots[:, None] - knots) / tau) @ m
    return wave * c / np.sqrt(np.diag(c)[:, None] * np.diag(c))


def check():
    rng = np.random.default_rng(9011)
    worst = 0.0
    tests = 0
    for i in range(3):
        t = np.sort(rng.uniform(0, 6, 63))
        clocks = np.array(
            [[1.11, 0.27, 0.115], [2.22 if i != 2 else 1.11, 0.27, 0.115]]
        )
        templates = a.model.profile(t, clocks)
        y = rng.normal(0, 0.001, len(t)) - 0.008 * templates[0] - 0.003 * templates[1]
        blocks = np.floor(t / 1.5)
        drift = np.unique(blocks)[:, None] == blocks
        q = null_space(np.vstack([drift, t * drift]))
        noise = (blocks[:, None] == blocks) * np.exp(-abs(t[:, None] - t) / 0.03)

        def density(c, q=q, y=y):
            return multivariate_t.logpdf(q.T @ (-y), shape=5e-7 * q.T @ c @ q, df=4)

        baseline = density(noise)
        result = []
        for p in clocks[:, 0]:
            for tau in (None, 2 * p, 6 * p):
                kernel = covariance(t, p, tau)
                z = a.modes(t, p, tau)
                np.testing.assert_allclose(z.T @ z, kernel, atol=1.0e-12)
                for amp in (0.5, 2.0, 8.0):
                    result.append(noise + amp**2 * kernel)
        truth = []
        for family in [[], [0], [1], [0, 1]]:
            x = 32 * templates[family]
            terms = [density(c + x.T @ x) - baseline for c in [noise, *result]]
            truth.append(logsumexp(terms, b=[0.5] + [0.5 / 18] * 18))
        actual, _ = a.scores(t, y, clocks)
        worst = max(worst, float(np.max(abs(actual - truth))))
        tests += len(truth)
    if worst > 1.0e-5:
        raise ArithmeticError("dense activity score mismatch")
    print(f"{tests} mixture checks, largest absolute log-score error {worst:.3g}")


if __name__ == "__main__":
    check()
