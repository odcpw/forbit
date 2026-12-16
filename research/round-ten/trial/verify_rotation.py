"""Check the two-latitude calculation against dense Student densities on synthetic data."""

import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import null_space
from scipy.special import logsumexp, softmax
from scipy.stats import multivariate_t

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rotation10 as method

D = 1560 / 86400
GRID = 0.05 + np.array([0.5, 27.5, 76.5, 95.5]) / 96


def projected(phi, lat, j):
    mu = max(0, np.cos(lat) * np.cos(phi))
    return mu * (1 - 0.6 * (1 - mu)) * np.cos(j * phi)


def kernels(t, freq):
    """Integrate over stellar longitude, then over the finite exposure."""
    lag = t[:, None] - t
    wave = np.zeros_like(lag)
    norm = 0.0
    for lat in (0, np.pi / 4):
        for j in (1, 2):
            a = quad(
                projected, -np.pi, np.pi, args=(lat, j), points=[-np.pi / 2, np.pi / 2]
            )[0]
            w = 2 * np.pi * freq * j * (1 - 0.12 * np.sin(lat) ** 2)
            average = quad(lambda x, w=w: np.cos(w * x), -D / 2, D / 2)[0] / D
            wave += (a * average) ** 2 * np.cos(w * lag)
            norm += a * a
    wave /= norm
    u = np.linspace(t[0], t[-1], 5)
    interp = np.array([np.interp(t, u, row) for row in np.eye(5)])
    c = interp.T @ np.exp(-((u[:, None] - u) ** 2) / (2 * (2 / freq) ** 2)) @ interp
    return wave, wave * c / np.sqrt(np.outer(c.diagonal(), c.diagonal()))


def profile(t, period, epoch, width):
    """Quadrature of the unintegrated trapezoid, splitting at every corner."""

    def depth(x):
        return min(1, max(0, (0.5 * width - abs(x)) / (0.18 * width)))

    corners = width * np.array([-0.5, -0.32, 0.32, 0.5])
    offsets = (t - epoch + period / 2) % period - period / 2
    return [quad(depth, x - D / 2, x + D / 2, points=corners)[0] / D for x in offsets]


def reference(t, y, templates):
    blocks = np.floor(t / 1.5)
    d = np.unique(blocks)[:, None] == blocks
    q = null_space(np.vstack([d, t * d])).T
    same = blocks[:, None] == blocks
    noise = same * np.exp(-np.abs(t[:, None] - t) / 0.03)
    candidates = [noise]
    for f in GRID:
        for k, z in zip(kernels(t, f), method.modes(t, f), strict=True):
            np.testing.assert_allclose(z.T @ z, k, atol=1e-12, rtol=0)
            candidates.extend(noise + a * a * k for a in (0.5, 2, 8))

    v = -q @ y
    prior = np.array([0.5] + [0.5 / (len(candidates) - 1)] * (len(candidates) - 1))

    def density(c):
        return multivariate_t.logpdf(v, shape=(1e-6 / 2) * c, df=4)

    baseline = density(q @ noise @ q.T)
    scores, depths = [], []
    for cols in ([], [0], [1], [0, 1]):
        x = q @ templates[cols].T
        ll = []
        for c in candidates:
            cov = q @ c @ q.T + 32**2 * x @ x.T
            ll.append(density(cov) - baseline)
            if len(cols) == 2:
                # Conditional mean from the joint covariance of slopes and data.
                depths.append(32**2 * x.T @ np.linalg.solve(cov, v))
        scores.append(logsumexp(ll, b=prior))
    return np.array(scores), softmax(np.log(prior) + ll) @ depths


def check():
    rng = np.random.default_rng(5341)
    largest = np.zeros(2)
    for other in ([2.81, 0.09, 0.127], [3, 0.04, 0.16], [1.5, 0.04, 0.12]):
        clocks = np.array([[1.5, 0.04, 0.12], other])
        t = np.sort(
            np.concatenate(
                [
                    1.5 * b + rng.uniform(0, 0.52, 10)
                    for b in (0, 1, 3, 7, 15, 22, 29, 33)
                ]
            )
        )
        x = np.array([profile(t, *row) for row in clocks])
        np.testing.assert_allclose(
            method.activity.model.profile(t, clocks), x, atol=1e-11, rtol=0
        )
        y = (
            rng.normal(0, 0.001, len(t))
            + 0.003 * np.sin(2 * np.pi * t / 2.3)
            - np.array([0.008, 0.003]) @ x
        )
        truth = reference(t, y, x)
        estimated = method.scores(t, y, clocks, GRID)
        for i, (a, b) in enumerate(zip(truth, estimated, strict=True)):
            np.testing.assert_allclose(a, b, atol=(1e-5, 1e-8)[i], rtol=0)
            largest[i] = max(largest[i], np.max(abs(a - b)))
    print(
        f"12 log scores and 6 mean depths. Maximum absolute errors {largest[0]:.3g} and {largest[1]:.3g}."
    )


if __name__ == "__main__":
    check()
