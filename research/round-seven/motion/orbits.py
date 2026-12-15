"""Short geometric tracks at PS1. AU, days, radians and tangent-plane arcseconds."""

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
MU = 0.01720209895**2
C = 173.14463268467
ARC = 648000 / np.pi
# MPC observatory F51, longitude east, rho cos(phi') and rho sin(phi').
LON = np.deg2rad(203.74409)
F51 = EarthLocation.from_geocentric(
    *(6378.137 * np.array([0.936241 * np.cos(LON), 0.936241 * np.sin(LON), 0.351543])),
    unit=u.km,
)
DRAWS = 8


def observer(t):
    earth = get_body_barycentric("earth", t, ephemeris="builtin").xyz.to_value(u.au)
    sun = get_body_barycentric("sun", t, ephemeris="builtin").xyz.to_value(u.au)
    local = F51.get_gcrs_posvel(t)[0].xyz.to_value(u.au)
    return (earth - sun + local).T


def context(epochs, center):
    t = Time(epochs, format="mjd", scale="tai")
    mid = t[0] + (t[-1] - t[0]) / 2
    a, d = np.radians(center)
    basis = np.array(
        [
            [np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)],
            [-np.sin(a), np.cos(a), 0],
            [-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)],
        ]
    )
    return basis, (t.tdb - mid.tdb).jd, observer(mid), observer(t)


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def state(ctx, distance, tilt, offsets, factor, radial):
    basis, _, anchor, _ = ctx
    sight = unit(basis[0] + (offsets @ basis[1:]) / ARC)
    x = anchor + distance[:, None] * sight
    r = unit(x)
    prograde = unit(np.cross([0, -0.3977772, 0.9174821], r))
    normal = np.cross(r, prograde)
    direction = np.cos(tilt)[:, None] * prograde + np.sin(tilt)[:, None] * normal
    v = (factor[:, None] * direction + radial[:, None] * r) * np.sqrt(
        MU / np.linalg.norm(x, axis=1)
    )[:, None]
    if np.any((v * v).sum(1) * np.linalg.norm(x, axis=1) >= 2 * MU):
        raise ValueError("unbound state")
    return x[:, None, :], v[:, None, :]


def gravity(r):
    return -MU * r / np.linalg.norm(r, axis=-1, keepdims=True) ** 3


def integrate(x, v, dt, truth):
    if not truth:
        return x + v * dt + gravity(x) * dt**2 / 2
    # Independently propagate the injected worldline with velocity Verlet.
    step = dt / 16
    for _ in range(16):
        half = v + gravity(x) * step / 2
        x = x + half * step
        v = half + gravity(x) * step / 2
    return x


def tracks(ctx, distance, tilt, offsets, factor, radial, truth=False):
    basis, days, _, observatory = ctx
    x, v = state(ctx, distance, tilt, offsets, factor, radial)
    # Define x at the midpoint emission time. Iterate differential light travel.
    tau = days[None, :, None]
    for _ in range(3):
        delta = integrate(x, v, tau, truth) - observatory
        tau = (
            days[None, :, None]
            - (np.linalg.norm(delta, axis=2) - distance[:, None])[:, :, None] / C
        )
    sight = delta @ basis.T
    return ARC * sight[:, :, 1:] / sight[:, :, :1]


def bank(ctx):
    inv, tilt = np.meshgrid(np.linspace(1 / 65, 1 / 20, 97), np.linspace(-0.6, 0.6, 11))
    n = inv.size
    paths = tracks(
        ctx, 1 / inv.ravel(), tilt.ravel(), np.zeros((n, 2)), np.ones(n), np.zeros(n)
    )
    dt = ctx[1]
    linear = (
        paths[:, :1]
        + (paths[:, -1:] - paths[:, :1])
        * ((dt - dt[0]) / (dt[-1] - dt[0]))[None, :, None]
    )
    return paths, linear


def simulate(ctx, seed, shift):
    rng = np.random.default_rng(seed)
    n = DRAWS
    return tracks(
        ctx,
        1 / rng.uniform(1 / 60, 1 / 22, n),
        rng.uniform(-0.55, 0.55, n),
        rng.uniform(-4, 4, (n, 2)) + shift,
        rng.uniform(0.93, 1.07, n),
        rng.uniform(-0.08, 0.08, n),
        truth=True,
    )
