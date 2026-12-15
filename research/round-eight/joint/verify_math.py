"""Independent dense covariance and exposure quadrature check on synthetic data."""

import sys
from pathlib import Path

import numpy as np
from scipy.linalg import null_space
from scipy.stats import multivariate_t

sys.path.insert(0, str(Path(__file__).resolve().parent))
from model import DT, contrasts, evidence, profile


def reference(t, y, x):
    # Remove the drift in ORIGINAL coordinates and retain the full noise covariance.
    k = np.floor(t / 1.5)
    blocks = np.unique(k)[:, None] == k
    q = null_space(np.vstack([blocks, blocks * t]))
    u = q.T @ y
    v = q.T @ x
    noise = np.exp(-np.abs(t[:, None] - t) / 0.03) * (k[:, None] == k)
    cov = q.T @ noise @ q

    def marginal(C):
        return multivariate_t.logpdf(u, shape=5.0e-7 * C, df=4)

    return marginal(cov + 32**2 * v @ v.T) - marginal(cov)


def check():
    rng = np.random.default_rng(820)
    errors = []
    exposure = []
    for _ in range(8):
        t = np.sort(rng.uniform(0, 4.7, 76))
        # Independent continuous integration by fine rectangular quadrature.
        clocks = np.array([[1.14, 0.48, 0.12], [2.28, 0.48, 0.12], [1.14, 0.48, 0.12]])
        x = profile(t, clocks)
        for (p, h, w), actual in zip(clocks, x, strict=True):
            z = t[:, None] + DT * ((np.arange(4000) + 0.5) / 4000 - 0.5)
            gap = np.abs((z - h + p / 2) % p - p / 2)
            approx = np.clip((w / 2 - gap) / (0.18 * w), 0, 1).mean(axis=1)
            exposure.append(np.max(np.abs(approx - actual)))
        y = 0.02 * x[0] + 0.004 * x[1] + rng.normal(0, 0.001, len(t))
        g, n = contrasts(t, np.vstack([y, x]))
        one, two, _ = evidence(g, n)
        for cols, value in (([0], one[0]), ([0, 1], two[0, 1]), ([0, 2], two[0, 2])):
            errors.append(abs(reference(t, y, x[cols].T) - value))
    print(
        f"{len(errors)} dense checks. Worst log evidence error {max(errors):.3g}. Worst exposure error {max(exposure):.3g}."
    )
    if max(errors) > 1e-5 or max(exposure) > 1e-6:
        raise ValueError("numerical audit failed")


if __name__ == "__main__":
    check()
