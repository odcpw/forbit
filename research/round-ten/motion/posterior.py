"""Propagate short-arc uncertainty and average third-night flux predictions."""

import sys
from pathlib import Path

import numpy as np
from scipy.special import log_ndtr, logsumexp, ndtri
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import acquire  # noqa: F401

# isort: split
from linkage import THRESHOLD, index, tracks

TAU = 4.0
CUTOFF = 0.5
MIN_ESS = 16
OFFSET = np.stack(np.mgrid[-2:3, -2:3], axis=-1).reshape(-1, 2)


def centers(pixel, path, data, masks, frames):
    """Local two-dimensional astrometry, strictly on the first two visits."""
    found = []
    scale = []
    for j, (point, uv) in enumerate(zip(path, pixel(path), strict=True)):
        xy = np.rint(uv).astype(int) + OFFSET
        x, y = xy.T
        vals = np.where(masks[j, y, x], data[j, y, x], -np.inf)
        k = np.argmax(vals)
        if not np.isfinite(vals[k]):
            raise ValueError("coarse fit lacked a central pixel")
        peak = xy[k].astype(float)
        # Refine internal maxima only. No extrapolation outside this stamp.
        for axis, step in enumerate((5, 1)):
            if abs(OFFSET[k, axis]) == 2:
                continue
            l, c, r = vals[[k - step, k, k + step]]
            den = 2 * c - r - l
            if np.isfinite(den) and den > 0:
                peak[axis] += 0.5 * (r - l) / den
        jac = (pixel(point + np.eye(2) * 0.01) - uv).T / 0.01
        found.append(point + np.linalg.solve(jac, peak - uv))
        scale.append(
            np.clip(np.sqrt(2) * 0.25 * frames[j][3] / max(vals[k], 1), 0.10, 0.45)
        )
    return np.array(found), np.array(scale)


def kinematics(q, loc, speed, radial):
    return (
        1 / (1 / 40 + 0.003 * q[:, 0]),
        q[:, 1] * 0.3,
        loc + q[:, 2:] * 2,
        speed,
        radial,
    )


def tangents(ctx, loc, speed, radial, mu, observed, sigma):
    """Local Gaussian approximation conditional on a velocity quadrature node."""
    n = len(mu)
    eps = 1e-5
    shifted = mu[:, None, :] + np.vstack(
        [np.zeros(4), eps * np.eye(4), -eps * np.eye(4)]
    )
    y = tracks(
        ctx, *kinematics(shifted.reshape(-1, 4), loc, speed.repeat(9), radial.repeat(9))
    )
    residual = (
        (y.reshape(n, 9, -1, 2) - observed) / sigma[None, None, :, None]
    ).reshape(n, 9, -1)
    jac = (residual[:, 1:5] - residual[:, 5:]) / (2 * eps)
    precision = jac @ jac.transpose(0, 2, 1) + np.eye(4)
    rhs = mu + (jac @ residual[:, 0, :, None])[:, :, 0]
    return precision, rhs


def cloud(ctx, later, loc, fit, observed, sigma, order=5, power=6):
    """Positive-weight integration, conditional on a single detected branch."""
    # Integrate the two weakly constrained components by product quadrature.
    r, w = np.polynomial.legendre.leggauss(order)
    speed = 1 + np.repeat(r, order) * 0.05
    radial = np.tile(r, order) * 0.08
    weight = np.outer(w, w).ravel() / 4
    state, shift, _ = fit
    seed = np.r_[
        (1 / state[0][0] - 1 / 40) / 0.003, state[1][0] / 0.3, (shift - loc) / 2
    ]
    mu = np.tile(seed, (len(weight), 1))
    for _ in range(4):
        h, b = tangents(ctx, loc, speed, radial, mu, observed, sigma)
        mu -= np.linalg.solve(h, b[..., None])[..., 0]
        mu = np.clip(mu, -2, 2)
    h, _ = tangents(ctx, loc, speed, radial, mu, observed, sigma)
    l = np.linalg.cholesky(h)
    # Stratification: the marginal likelihood at each velocity contributes
    # to its final weight. Normalizing separately per node would erase it.
    z = ndtri(qmc.Sobol(4, scramble=True, seed=10731).random_base2(power))
    proposal = mu[:, None, :] + z @ np.linalg.inv(l)
    ld = np.log(np.diagonal(l, axis1=1, axis2=2)).sum(1)
    base = np.log(weight) - ld
    logw = base[:, None] + 0.5 * ((z * z).sum(1) - (proposal * proposal).sum(2))
    q = proposal.reshape(-1, 4)
    use = np.max(np.abs(q), axis=1) <= 2
    if not use.any():
        return None
    args = kinematics(
        q[use], loc, speed.repeat(len(z))[use], radial.repeat(len(z))[use]
    )
    early = tracks(ctx, *args)
    residual = (early - observed) / sigma[None, :, None]
    lw = logw.ravel()[use] - 0.5 * (residual * residual).sum((1, 2))
    prob = np.exp(lw - logsumexp(lw))
    if not np.isfinite(prob).all() or abs(prob.sum() - 1) > 1e-7:
        raise ValueError("invalid path weights")
    late = tracks(later, *args)
    mu_t = np.einsum("i,ijk->jk", prob, early)
    mu_f = np.einsum("i,ijk->jk", prob, late)
    return prob, mu_t, mu_f, late


def logflux(total):
    """Positive shared amplitude versus zero at a prespecified path."""
    z = total / np.sqrt(3 + 1 / TAU**2)
    return -0.5 * np.log1p(3 * TAU**2) + 0.5 * z * z + np.log(2) + log_ndtr(z)


LIMIT = logflux(THRESHOLD * np.sqrt(3))


def integrate(prob, valid, totals):
    # Missing paths contribute neutral likelihood, never a measured zero.
    if prob[valid].sum() < CUTOFF:
        return None
    terms = np.zeros_like(prob)
    terms[valid] = logflux(totals[valid])
    return float(logsumexp(terms, b=prob))


def votes(future, obs, orbit, draws):
    """Score the two point forecasts and the distribution on the same image."""

    def sample(paths):
        ids, valid = index(future[1](paths), future[2][1])
        vals = np.clip(obs.ravel()[ids].astype(float), -6, 6).sum(0)
        return vals, valid

    def point(path):
        value, ok = sample(path[None])
        return bool(value[0] >= THRESHOLD * np.sqrt(3)) if ok[0] else None

    baseline = point(orbit)
    if draws is None or 1 / (draws[0] @ draws[0]) < MIN_ESS:
        return baseline, None, None
    prob, _, mu, paths = draws
    vals, ok = sample(paths)
    evidence = integrate(prob, ok, vals)
    return baseline, point(mu), None if evidence is None else bool(evidence >= LIMIT)
