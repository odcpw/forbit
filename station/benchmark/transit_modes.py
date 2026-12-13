"""Training-only, conditional evidence for a small dictionary of transit modes.

Depth is shared across quarters. Marginalize its positive amplitude, stellar
parameters, duration, inclination and quarter calibration. Epoch and period
were selected on these data, so scores are not discovery probabilities.
"""

import numpy as np
from comb import proposals
from process_noise import Noise
from scipy.special import log_ndtr, logsumexp

DURATIONS = np.array([0.04, 0.06, 0.08, 0.11, 0.15, 0.21, 0.29])
# Three-point quadrature for independent normal log R and log g priors.
ABSCISSA = np.array([-np.sqrt(3), 0, np.sqrt(3)])
WEIGHT = np.array([1.0, 4.0, 1.0]) / 6
# Relative throughput, with independent three percent uncertainty per quarter.
GAIN = np.array(np.meshgrid(1 + 0.03 * ABSCISSA, 1 + 0.03 * ABSCISSA)).reshape(2, -1)
LOG_WEIGHT = np.log(np.outer(WEIGHT, WEIGHT).ravel())


def host(radius, logg):
    valid = (
        np.isfinite(radius)
        and np.isfinite(logg)
        and 0.05 < radius < 50
        and 1 < logg < 6
    )
    if not valid:
        radius, logg = 1.0, 4.438
    return dict(radius=float(radius), logg=float(logg), fallback=not bool(valid))


def priors(periods, star):
    # Rho/rho_sun = (g/g_sun)/(R/R_sun). Use the same latent radius
    # for both the duration distribution and the positive depth scale.
    r = np.repeat(
        star["radius"] * np.exp((0.35 if star["fallback"] else 0.20) * ABSCISSA), 3
    )
    g = np.tile(star["logg"] + (0.4 if star["fallback"] else 0.2) * ABSCISSA, 3)
    rho = 10 ** (g - 4.438) / r
    impact = (np.arange(12) + 0.5) / 12
    central = 0.0756 * (periods[:, None] / rho) ** (1 / 3)
    duration = central[:, :, None] * np.sqrt(1 - impact**2)
    # Discretize a circular chord distribution with 20% log scatter for
    # orbital speed. The width grid has a bounded support at short period.
    z = np.log(duration[:, :, :, None] / DURATIONS) / 0.20
    weights = np.exp(-0.5 * z * z).mean(axis=2)
    weights *= DURATIONS[None, None, :] < 0.15 * periods[:, None, None]
    weights /= weights.sum(axis=2, keepdims=True)
    tau = (np.array([1.5, 3.0, 7.0]) * 0.00916 / r[:, None]) ** 2
    return tau, weights


def positive_logbf(u, v, tau):
    """Exact integral over a half-normal depth for log L = u*depth - v*depth²/2."""
    z = u / np.sqrt(v + tau**-2)
    return 0.5 * (z * z - np.log1p(v * tau * tau)) + np.log(2) + log_ndtr(z)


def bank(noise, modes):
    p, e = np.array([(m["period"], m["epoch"]) for m in modes]).T
    dt = noise.t[:, None] - e
    x = abs(dt - p * np.rint(dt / p))
    # Convolve a box with one 29.4-minute long-cadence exposure.
    h = np.clip(0.5 + (DURATIONS / 2 - x[:, :, None]) / 0.0204336, 0, 1)
    h = h.reshape(len(dt), -1)
    hp = noise.project(h)
    u = np.array([noise.datum[sl] @ h[sl] for sl in noise.segments])
    gram = np.array([h[sl].T @ hp[sl] for sl in noise.segments])
    return u, gram


def rank(noise, modes, star, limit=6):
    """Greedy conditional search. Project previous modes out in both quarters.

    A selected epoch and duration become unconstrained nuisance regressors
    in subsequent steps. No held-out flux is involved.
    """
    if len(noise.segments) != 2 or np.any(noise.quarters > 11):
        raise ValueError("Two early quarters required")
    if not modes:
        return []
    p = np.array([m["period"] for m in modes])
    tau, mass = priors(p, star)
    u, gram = bank(noise, modes)
    chosen = []
    eligible = np.ones(len(p), bool)
    width = len(DURATIONS)
    # Prior cell for epoch and log period at this span. A local approximation,
    # not a trials-corrected significance or a global Bayes factor.
    cell = DURATIONS[None, :] ** 2 / (np.ptp(noise.t) * p[:, None])
    logprior = np.log(np.maximum(mass.transpose(0, 2, 1), 1e-300)) + LOG_WEIGHT
    logprior += np.log(cell[:, :, None])
    for _ in range(limit):
        v = np.diagonal(gram, axis1=1, axis2=2)
        ok = np.all(v > 0, axis=0)
        if not np.any(eligible):
            break
        # Marginalize the two gains before integrating over host properties.
        gu = GAIN.T @ u
        gv = (GAIN.T**2) @ np.maximum(v, 0)
        bf = positive_logbf(gu[:, :, None, None], gv[:, :, None, None], tau)
        integrated = logsumexp(
            bf + LOG_WEIGHT[:, None, None, None], axis=(0, 3)
        ) - np.log(tau.shape[1])
        grid = logsumexp(integrated.reshape(len(p), width, -1) + logprior, axis=2)
        grid[~ok.reshape(len(p), width)] = -np.inf
        grid[DURATIONS[None, :] >= 0.15 * p[:, None]] = -np.inf
        scores = logsumexp(grid, axis=1)
        scores[~eligible] = -np.inf
        j = int(np.argmax(scores))
        if not np.isfinite(scores[j]):
            break
        d = int(grid[j].argmax())
        index = j * width + d
        chosen.append(
            dict(
                **modes[j],
                score=float(scores[j]),
                map_days=float(DURATIONS[d]),
                depth_ppm=float(1e6 * u[:, index].sum() / v[:, index].sum()),
            )
        )
        eligible[abs(p / p[j] - 1) < 0.0012] = False
        # Schur complement in the GP metric. Recompute evidence after removing
        # all templates' overlap with this transit train.
        for a, b in zip(u, gram):
            col = b[:, index].copy()
            a -= col * (a[index] / col[index])
            b -= np.outer(col, col) / col[index]
    return chosen


def search(early, star, archived=()):
    if np.any(early[4] > 11):
        raise ValueError("Reserve quarters must remain unseen")
    gp = Noise(early)
    modes = proposals(gp, early[2], archived)
    return dict(
        modes=rank(gp, modes, star),
        noise=gp.stats,
        raw=[m["period"] for m in modes if m["source"] == "comb"],
    )
