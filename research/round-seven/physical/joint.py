"""Finite physical hypotheses for calibrated, disjoint follow-up measurements."""

import sys
from dataclasses import dataclass
from itertools import product
from pathlib import Path

import numpy as np
from scipy.special import logsumexp, ndtr

RESEARCH = Path(__file__).resolve().parents[2]
sys.path[:0] = [
    str(RESEARCH / "round-four/physical"),
    str(RESEARCH / "round-six/physical"),
]
from attribution import amplitude
from bridge import leverage

# (solar mass, radius in solar units). Dark transiting object approximation.
BODIES = {
    "planet": ((0.00015, 0.055), (0.00055, 0.085), (0.001, 0.11)),
    "binary": ((0.09, 0.11), (0.14, 0.155), (0.20, 0.21)),
}
CLASSES = ("target_planet", "target_binary", "neighbor_planet", "neighbor_binary")
RATIOS = (0.5, 1.0, 2.0)
NODES = (-(3**0.5), 0.0, 3**0.5)
WEIGHTS = (1 / 6, 2 / 3, 1 / 6)
GM = 1.3271244e11
RSUN = 695700.0


@dataclass(frozen=True)
class Star:
    mass: float
    radius: float
    flux: float
    xy: tuple  # tangent-plane pixels at reference epoch
    motion: tuple  # pixels/year
    sigma_position: float
    sigma_motion: float


@dataclass(frozen=True)
class Roll:
    image: np.ndarray  # out minus in, at mid-event in total scene flux units
    sigma: np.ndarray
    years: float
    angle: float  # radians, sky to detector
    width: float  # calibrated Gaussian response in pixels
    pointing_error: float
    fractional_gain_error: float


@dataclass(frozen=True)
class Scene:
    clock: tuple  # P, t0, 1-sigma uncertainties in P and t0, days
    stars: tuple
    rolls: tuple = ()
    durations: tuple = ()  # (T14, T23, sigma14, sigma23) independent photometry
    velocities: tuple = ()  # one (N,3) array per instrument, BJD-TDB, km/s, km/s
    ground: tuple = ()  # independent (BJD-TDB, error_days) midtimes


def require(ok):
    if not ok:
        raise ValueError("invalid or degenerate physical inputs")


def clocks(clock):
    p, t, dp, dt = clock
    require(
        np.isfinite(clock).all() and p > 0 and 0 <= dp < p / 10 and 0 <= dt < p / 10
    )
    # Three-node Gaussian quadrature for the independent timing prior.
    grid = np.array(
        [
            (
                ratio,
                (p + dp * NODES[i]) * ratio,
                t + dt * NODES[j],
                np.log(WEIGHTS[i] * WEIGHTS[j] / len(RATIOS)),
            )
            for ratio, i, j in product(RATIOS, range(3), range(3))
        ]
    )
    return grid.T


def time_cost(p, t, ground):
    if not len(ground):
        return np.zeros_like(p)
    y, s = np.asarray(ground, dtype=float).T
    require(np.isfinite([y, s]).all() and np.all(s > 0) and len(np.unique(y)) == len(y))
    # Follow-up windows are selected. Absence of another transit is not evidence.
    phase = (y - t[:, None]) / p[:, None]
    return np.sum(((phase - np.rint(phase)) * p[:, None] / s) ** 2, axis=1)


def geometry(star, body, b, p):
    """Circular detached transit with T14 and T23 contact times, days."""
    mass, radius = body
    k = radius / star.radius
    scaled = (GM * (mass + star.mass) * (86400 * p / (2 * np.pi)) ** 2) ** (1 / 3) / (
        RSUN * star.radius
    )
    require(k > 0 and 0 <= b <= 1 - k and np.all(scaled > 1 + k))
    sine = np.sqrt(1 - (b / scaled) ** 2)

    def duration(sign):
        return (
            p / np.pi * np.arcsin(np.sqrt((1 + sign * k) ** 2 - b**2) / (scaled * sine))
        )

    semi = amplitude(star.mass, mass, 1.0, 0.0) * sine / p ** (1 / 3)
    return star.flux * k * k, duration(1), duration(-1), semi


def rotation(theta):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s], [s, c]])


def response(n, x, y, width):
    """Pixel-integrated Gaussian. Keep flux that falls outside the window lost."""
    require(0 < width and n >= 5)
    grid = np.arange(n + 1) - n / 2

    def kernel(t):
        return np.diff(ndtr((grid - t) / width))

    return np.outer(kernel(y), kernel(x))


def plate(star, r):
    image = np.asarray(r.image)
    n = image.shape[0]
    sigma = np.asarray(r.sigma)
    require(
        image.shape == sigma.shape == (n, n)
        and np.isfinite([image, sigma]).all()
        and np.all(sigma > 0)
        and r.pointing_error >= 0
        and r.fractional_gain_error >= 0
    )
    matrix = rotation(r.angle)
    x, y = matrix @ (np.array(star.xy) + r.years * np.array(star.motion))
    psf = response(n, x, y, r.width)
    step = 1e-4
    gradient = np.column_stack(
        [
            (
                (
                    response(n, x + u, y + v, r.width)
                    - response(n, x - u, y - v, r.width)
                )
                / (2 * step)
            ).ravel()
            for u, v in ((step, 0.0), (0.0, step))
        ]
    )
    # A single external astrometric solution is shared by all rolls, not multiplied.
    sky = gradient @ matrix
    shared = np.column_stack(
        [sky * star.sigma_position, sky * r.years * star.sigma_motion]
    )
    local = np.column_stack(
        [gradient * r.pointing_error, psf.ravel() * r.fractional_gain_error]
    )
    return image.ravel(), sigma.ravel(), psf.ravel(), shared, local


def imaging(star, rolls):
    """Marginalize first-order calibration errors as a low-rank covariance."""
    if not rolls:
        return lambda depth: (0.0, 0.0)
    from scipy.linalg import block_diag

    y, s, z, shared, local = zip(*(plate(star, r) for r in rolls), strict=True)
    y, s, z = map(np.concatenate, (y, s, z))
    h = np.column_stack([np.vstack(shared), block_diag(*local)]) / s[:, None]
    gram = h.T @ h

    def costs(depth):
        residual = (y - depth * z) / s
        rhs = depth * h.T @ residual
        chol = np.linalg.cholesky(np.eye(gram.shape[0]) + depth**2 * gram)
        w = np.linalg.solve(chol, rhs)
        chi = max(0.0, float(residual @ residual - w @ w))
        # Keep the determinant. Dropping it rewards overly uncertain hypotheses.
        return chi, 2 * np.log(np.diag(chol)).sum()

    return costs


def velocity(p, t, instruments):
    """Quadratic cost in semiamplitude after removing instrument offsets and drift."""
    aa, ab, bb = np.zeros((3, len(p)))
    dof = 0
    for visits in instruments:
        dates, y, s = np.asarray(visits, dtype=float).T
        require(
            len(dates) >= 3
            and np.ptp(dates) > 0
            and np.isfinite([dates, y, s]).all()
            and np.all(s > 0)
        )
        trend = np.column_stack([np.ones(len(y)), dates - dates.mean()]) / s[:, None]
        q = np.linalg.qr(trend)[0]
        phase = (dates - t[:, None]) / p[:, None]
        orbit = -np.sin(2 * np.pi * phase) / s
        orbit -= (orbit @ q) @ q.T
        obs = y / s
        obs -= q @ (q.T @ obs)
        aa += np.sum(orbit**2, axis=1)
        ab += orbit @ obs
        bb += obs @ obs
        dof += len(dates) - 2

    def cost(k):
        return np.maximum(0.0, aa * k**2 - 2 * ab * k + bb)

    return cost, dof


def posterior(scene, priors=None):
    """Conditional model weights. Heterogeneous alternatives share nuisance parameters."""
    stars = scene.stars
    require(
        len(stars) == 2
        and all(
            a.mass > 0
            and a.radius > 0
            and a.flux > 0
            and len(a.xy) == len(a.motion) == 2
            and np.isfinite([*a.xy, *a.motion]).all()
            and a.sigma_position >= 0
            and a.sigma_motion >= 0
            for a in stars
        )
        and sum(a.flux for a in stars) <= 1.0000001
    )
    priors = np.full(4, 0.25) if priors is None else np.asarray(priors, dtype=float)
    require(priors.shape == (4,) and np.all(priors > 0) and np.isclose(sum(priors), 1))
    ratios, p, t, logw = clocks(scene.clock)
    tm = time_cost(p, t, scene.ground)
    rv, nrv = velocity(p, t, scene.velocities)
    models = [imaging(a, scene.rolls) for a in stars]
    terms = []
    for i, kind in enumerate(CLASSES):
        source = i // 2
        bodies = BODIES[kind.split("_")[1]]
        samples = []
        for body, b in product(bodies, (0.0, 0.25, 0.50, 0.70)):
            depth, total, flat, k = geometry(stars[source], body, b, p)
            pixels, determinant = models[source](depth)
            widths = np.zeros_like(p)
            if len(scene.durations):
                a, d, e, f = scene.durations
                require(e > 0 and f > 0 and np.isfinite(scene.durations).all())
                widths = ((a - total) / e) ** 2 + ((d - flat) / f) ** 2
            # HIRES and APF observe the target. A neighbor's orbit does not move it.
            costs = np.stack(
                [
                    tm,
                    rv(k if source == 0 else np.zeros_like(k)),
                    widths,
                    np.full_like(p, pixels),
                ]
            )
            loglike = logw - 0.5 * (np.sum(costs, axis=0) + determinant)
            samples.append((loglike, costs))
        terms.append(samples)
    scores = np.array([[z[0] for z in m] for m in terms]) + np.log(
        priors[:, None, None] / len(samples)
    )
    require(np.isfinite(scores).all())
    weights = np.exp(scores - logsumexp(scores))
    best = int(np.argmax(weights.sum(axis=(1, 2))))
    clock = int(np.argmax([weights[:, :, ratios == r].sum() for r in RATIOS]))
    k, j, h = np.unravel_index(np.argmax(scores), scores.shape)
    chi = terms[k][j][1][:, h]
    dims = np.array(
        [
            len(scene.ground),
            nrv,
            2 * int(bool(len(scene.durations))),
            sum(r.image.size for r in scene.rolls),
        ]
    )
    # Diagnostic holds are deliberately outside the probability calculation.
    holds = []
    # Plate translation is common to the two predictions, so it cancels
    # when checking whether the external positions can be distinguished.
    for roll in scene.rolls:
        delta = np.subtract(stars[0].xy, stars[1].xy) + roll.years * np.subtract(
            stars[0].motion, stars[1].motion
        )
        var = sum(
            a.sigma_position**2 + (roll.years * a.sigma_motion) ** 2 for a in stars
        )
        if delta @ delta <= 9 * var:
            holds.append("unresolved")
            break
    if len(scene.rolls) < 2 or max(
        (abs(np.sin(r.angle - s.angle)) for r in scene.rolls for s in scene.rolls),
        default=0,
    ) < np.sin(np.deg2rad(20)):
        holds.append("rolls")
    if (
        len(scene.ground) < 2
        or np.ptp(np.asarray(scene.ground)[:, 0]) < 0.5 * scene.clock[0]
    ):
        holds.append("ground")
    if not len(scene.durations):
        holds.append("duration")
    factor = RATIOS[clock]
    c = scene.clock
    if not any(
        leverage(
            np.asarray(v)[:, 0], (factor * c[0], c[1], factor * 3 * c[2], 3 * c[3])
        )
        for v in scene.velocities
    ):
        holds.append("phase")
    if np.any(chi > dims + 6 * np.sqrt(2 * dims)):
        holds.append("incompatible")
    if weights[best, :, ratios == factor].sum() < 0.95:
        holds.append("ambiguous")
    return {
        "weights": dict(zip(CLASSES, weights.sum(axis=(1, 2)).tolist(), strict=True)),
        "period_weights": dict(
            zip(
                RATIOS,
                [float(weights[:, :, ratios == r].sum()) for r in RATIOS],
                strict=True,
            )
        ),
        "family": CLASSES[best],
        "period_factor": factor,
        "holds": holds,
    }
