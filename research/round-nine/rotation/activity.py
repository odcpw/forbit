"""Shared evolving-spot covariance on training data, conditional on two proposed clocks."""

import sys
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.special import ive, logsumexp

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / "round-eight/joint"))
import model

D = 1560 / 86400
HARMONICS = 3
SCALES = (0.5, 2.0, 8.0)
FAMILIES = ((), (1,), (2,), (1, 2))
LIMIT = np.log(20.0)
model.DT = D


def carrier(t, period):
    """The first three nonconstant harmonics of a periodic squared-exponential GP."""
    j = np.arange(1, HARMONICS + 1)
    weights = ive(j, 1.0)
    amp = np.sqrt(weights / weights.sum()) * np.sinc(j * D / period)
    angle = 2 * np.pi * j[:, None] * t / period
    return np.vstack([amp[:, None] * np.cos(angle), amp[:, None] * np.sin(angle)])


def envelope(t, lifetime):
    """Linear interpolation of a Markov OU process at 9 knots, normalized at each time."""
    step = (t[-1] - t[0]) / 8
    nodes = t[0] + np.arange(9) * step
    basis = np.maximum(1 - np.abs(t[:, None] - nodes) / step, 0)
    cov = np.exp(-np.abs(nodes[:, None] - nodes) / lifetime)
    u = basis @ cholesky(cov, lower=True)
    return (u / np.linalg.norm(u, axis=1)[:, None]).T


def modes(t, period, lifetime):
    wave = carrier(t, period)
    if lifetime is None:
        return wave
    env = envelope(t, lifetime)
    return (wave[:, None, :] * env[None, :, :]).reshape(-1, len(t))


def condition(g, amp):
    """Schur complement eliminating the rotating harmonic coefficients."""
    h = g[:3, :3]
    if not amp:
        return h, 0.0
    a = np.eye(len(g) - 3) + amp**2 * g[3:, 3:]
    r = cholesky(a, lower=True, check_finite=False)
    v = solve_triangular(r, amp * g[3:, :3], lower=True, check_finite=False)
    return h - v.T @ v, np.log(np.diag(r)).sum()


def relative(g, n, amps):
    """Return all family log likelihoods on a common normalization, plus pair depths."""
    raw = g[0, 0] + 2.0e-6
    for amp in amps:
        h, charge = condition(g, amp)
        if h[0, 0] + 2.0e-6 <= 0:
            raise ArithmeticError("negative residual energy")
        base = (2 + n / 2) * np.log(raw / (h[0, 0] + 2.0e-6)) - charge
        single, pair, depth = model.evidence(h, n)
        yield (
            base + np.array([0.0, single[0], single[1], pair[0, 1]]),
            np.array([depth[0, 1], depth[1, 0]]),
        )


def scores(t, y, clocks):
    """Integrate amplitudes, phase evolution and covariance choice for each explanation."""
    rows = np.vstack([-y, model.profile(t, clocks)])
    gram, n = model.contrasts(t, rows)
    items = list(relative(gram, n, [0.0]))
    for period in clocks[:, 0]:
        for lifetime in (None, 2 * period, 6 * period):
            g, k = model.contrasts(t, np.vstack([rows, modes(t, period, lifetime)]))
            if k != n:
                raise ArithmeticError("inconsistent contrast basis")
            items.extend(relative(g, n, SCALES))
    ll, depths = map(np.asarray, zip(*items, strict=True))
    # Half prior mass on no extra variability. Split the rest symmetrically.
    prior = np.full(len(items), 0.5 / (len(items) - 1))
    prior[0] = 0.5
    weighted = ll + np.log(prior)[:, None]
    marginal = logsumexp(weighted, axis=0)
    mean = np.exp(weighted[:, -1] - marginal[-1]) @ depths
    return marginal, mean


def support(t, y, clocks):
    logs, mean = scores(t, y, np.asarray(clocks))
    return bool(
        np.all(np.isfinite(logs))
        and np.all(mean > 0)
        and logs[-1] - max(logs[:-1]) >= LIMIT
    )
