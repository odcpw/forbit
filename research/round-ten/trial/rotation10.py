"""Photometric nuisance model with an independent rotation rate and two latitude bands."""

import sys
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky
from scipy.special import logsumexp

NINE = Path(__file__).resolve().parents[2] / "round-nine"
sys.path.insert(0, str(NINE / "rotation"))
import activity

# Midpoints of a uniform prior, in cycles per day. No peak picking or injected clocks.
FREQUENCIES = 0.05 + (np.arange(96) + 0.5) / 96
LAT = np.deg2rad([0.0, 45.0])
RATES = 1 - 0.12 * np.sin(LAT) ** 2
J = np.array([1, 2])
LINES = (RATES[:, None] * J).ravel()


def visibility():
    # Equator-on, linear limb darkening coefficient 0.6. Small dark patches.
    # For |longitude|<pi/2 the integrals of cos(phi)*cos(j phi) and
    # cos^2(phi)*cos(j phi) for j=1,2 are (pi/2,2/3) and (4/3,pi/4).
    k = np.cos(LAT)[:, None]
    a = 0.4 * k * np.array([np.pi / 2, 2 / 3]) + 0.6 * k**2 * np.array(
        [4 / 3, np.pi / 4]
    )
    return a.ravel() / np.linalg.norm(a)


WEIGHT = visibility()


def modes(t, freq):
    omega = LINES * freq
    phase = 2 * np.pi * omega[:, None] * t
    coeff = (WEIGHT * np.sinc(omega * activity.D))[:, None]
    static = np.vstack((np.cos(phase) * coeff, np.sin(phase) * coeff))
    knots = np.linspace(t[0], t[-1], 5)
    steps = np.abs(knots[:, None] - knots)
    basis = np.maximum(0, 1 - abs(t[:, None] - knots) / (knots[1] - knots[0]))
    cov = np.exp(-0.5 * (steps * freq / 2) ** 2)
    factor = basis @ cholesky(cov, lower=True)
    factor /= np.linalg.norm(factor, axis=1, keepdims=True)
    changing = (static[:, None, :] * factor.T[None, :, :]).reshape(-1, len(t))
    return static, changing


def scores(t, y, pair, grid=FREQUENCIES):
    rows = np.vstack([-y, activity.model.profile(t, pair)])
    common, n = activity.model.contrasts(t, rows)
    items = list(activity.relative(common, n, [0]))
    for f in grid:
        fixed, evolving = modes(t, f)
        allrows = np.vstack([rows, fixed, evolving])
        g, k = activity.model.contrasts(t, allrows)
        if k != n:
            raise ArithmeticError("changed residual dimension")
        idx = np.r_[:3, 3 + len(fixed) : len(g)]
        for sub in (g[: 3 + len(fixed), : 3 + len(fixed)], g[np.ix_(idx, idx)]):
            items.extend(activity.relative(sub, n, activity.SCALES))
    logs, depths = map(np.asarray, zip(*items, strict=True))
    prior = np.full(len(items), 0.5 / (len(items) - 1))
    prior[0] = 0.5
    weighted = logs + np.log(prior)[:, None]
    marginal = logsumexp(weighted, axis=0)
    return marginal, np.exp(weighted[:, -1] - marginal[-1]) @ depths


def support(t, y, clocks):
    ll, depth = scores(t, y, np.asarray(clocks))
    if not np.isfinite(ll).all() or not np.isfinite(depth).all():
        raise ArithmeticError("invalid likelihood")
    return bool(min(depth) > 0 and ll[-1] - max(ll[:-1]) >= activity.LIMIT)
