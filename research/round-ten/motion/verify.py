"""Independent flux quadrature and synthetic orbit quadrature convergence."""

import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parent))
from posterior import LIMIT, TAU, cloud, integrate, logflux, tracks


def direct(total):
    def density(a):
        return (
            np.sqrt(2 / np.pi)
            / TAU
            * np.exp(total * a - 1.5 * a * a - (a / TAU) ** 2 / 2)
        )

    return np.log(quad(density, 0, np.inf, epsabs=1e-13, epsrel=1e-12)[0])


def synthetic(first, second):
    # Fictitious tangent plane and circular observer, with no archive data.
    ob = np.radians(23.4393)

    def ctx(days):
        u = days * 2 * np.pi / 365.25
        observer = np.array(
            [np.cos(u), np.sin(u) * np.cos(ob), np.sin(u) * np.sin(ob)]
        ).T
        return np.eye(3)[[1, 2, 0]], days, np.array([1.0, 0.0, 0.0]), observer

    times = 0.02 * np.arange(-1, 2)
    early = ctx(np.r_[times - first / 2, times + first / 2])
    late = ctx(times + first / 2 + second)
    loc = np.array([12.0, -18.0])
    fit = ((np.array([40.0]), np.array([0.2])), loc, 0)
    x = (
        np.array([41.0]),
        np.array([0.18]),
        loc[None] + [0.1, -0.35],
        np.array([1.01]),
        np.array([0.022]),
    )
    actual = tracks(early, *x, truth=True)[0]
    sigma = np.full(6, 0.15)
    quick = cloud(early, late, loc, fit, actual, sigma)
    dense = cloud(early, late, loc, fit, actual, sigma, order=11, power=9)
    return float(np.linalg.norm(quick[2] - dense[2], axis=1).max())


def check():
    x = np.linspace(-18, 18, 49)
    residual = max(abs(logflux(v) - direct(v)) for v in x)
    print(f"Maximum log flux discrepancy {residual:.3g}")
    # A point mass reproduces the original vote. Duplicating states has no effect.
    prob = np.array([0.25, 0.25, 0.50])
    valid = np.ones(3, dtype=bool)
    z = np.full(3, np.sqrt(3) * 6)
    assert abs(integrate(prob, valid, z) - LIMIT) < 1e-10
    assert integrate(prob, ~valid, z) is None
    # Missing paths carry likelihood one even if an arbitrary pixel is supplied.
    valid[-1] = False
    expected = np.log(0.5 * (1 + np.exp(direct(z[0]))))
    z[-1] = -18
    assert abs(integrate(prob, valid, z) - expected) < 1e-10
    if residual > 1e-9:
        raise ValueError("flux integration error")
    shifts = [synthetic(a, b) for a, b in ((1, 3), (6, 8), (12, 1))]
    print(
        f"Maximum forecast movement at higher integration order {max(shifts):.5f} arcsec"
    )


if __name__ == "__main__":
    check()
