"""Study C predictor. Input is one anonymous anchor plus test timestamps only."""

import json
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time
from scipy.special import ndtri

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "round-seven/motion"))
import orbits as orbit

N = 36
STEP = 10.0


def direction(coords):
    a, d = np.radians(np.array(coords)).T
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], axis=-1)


def axes(anchor):
    center = orbit.unit(np.mean(direction([row[1:] for row in anchor]), axis=0))
    east = orbit.unit(np.cross([0.0, 0.0, 1.0], center))
    return np.stack([center, east, np.cross(center, east)])


def projected(vec, basis):
    p = vec @ basis.T
    if np.any(p[..., 0] <= 0):
        raise ValueError("outside tangent plane")
    return orbit.ARC * p[..., 1:] / p[..., :1]


def motion(anchor):
    basis = axes(anchor)
    xy = projected(direction([r[1:] for r in anchor]), basis)
    t = Time([r[0] for r in anchor], format="mjd", scale="utc").tdb
    dt = (t - t.mean()).jd
    return xy.mean(axis=0), dt @ xy / (dt @ dt), t, dt, basis


def states(offset, velocity, t, dt, basis):
    # Fit at the mean reception time. The heliocentric position and velocity
    # refer to emission at this epoch minus the corresponding light time.
    obs = orbit.observer(t)
    sight = orbit.unit(basis[0] + offset @ basis[1:] / orbit.ARC)
    q = ndtri((np.arange(5) + 0.5) / 5)
    inv, radial, east, north = (
        a.ravel()
        for a in np.meshgrid(np.linspace(1 / 80, 1 / 20, 49), [-0.25, 0, 0.25], q, q)
    )
    d = 1 / inv[:, None]
    pos = obs.mean(axis=0) + d * sight
    drift = velocity + np.stack([east, north], axis=1) * 0.15 / np.linalg.norm(dt)
    v0 = dt @ obs / (dt @ dt) + d * (drift @ basis[1:]) / orbit.ARC
    normal = orbit.unit(pos)
    mu_r = orbit.MU / np.linalg.norm(pos, axis=1)
    rate = (radial * np.sqrt(mu_r) - np.sum(v0 * normal, axis=1)) / (normal @ sight)
    vel = v0 + rate[:, None] * sight
    ok = np.sum(vel**2, axis=1) < 2 * mu_r
    return pos[ok], vel[ok], d[ok]


def cell(xy):
    return np.floor(np.array(xy) / STEP).astype(int)


def region(center, paths=()):
    nearby = cell(center) + np.indices((15, 15)).reshape(2, -1).T - 7
    votes = {tuple(p): 0 for p in nearby}
    for p in cell(paths):
        k = tuple(p)
        votes[k] = votes.get(k, 0) + 1

    def rank(k):
        return (
            -votes[k],
            sum(((i + 0.5) * STEP - x) ** 2 for i, x in zip(k, center, strict=True)),
            k,
        )

    return np.array(sorted(votes, key=rank)[:N]).tolist()


def predict(case):
    if (
        set(case) != {"anchor", "times"}
        or len(case["times"]) not in (1, 2)
        or not all(isinstance(t, (int, float)) for t in case["times"])
        or not all(len(row) == 3 for row in case["anchor"])
        or not case["times"][0] < case["anchor"][0][0]
        or (len(case["times"]) == 2 and not case["times"][1] > case["anchor"][-1][0])
    ):
        raise ValueError("unexpected input")
    xy, velocity, t, dt, basis = motion(case["anchor"])
    pos, vel, d = states(xy, velocity, t, dt, basis)
    tests = Time(case["times"], format="mjd", scale="utc").tdb
    out = []
    for days, obs in zip((tests - t.mean()).jd, orbit.observer(tests), strict=True):
        linear = region(xy + days * velocity)
        bound = []
        if len(pos):
            tau = days
            for _ in range(3):
                # truth=True selects 16-step Verlet in the existing propagator.
                delta = orbit.integrate(pos, vel, tau, truth=True) - obs
                tau = (
                    days - (np.linalg.norm(delta, axis=1, keepdims=True) - d) / orbit.C
                )
            paths = projected(delta, basis)
            bound = region(paths.mean(axis=0), paths)
        out.append([linear, bound])
    return out


if __name__ == "__main__":
    print(json.dumps([predict(row) for row in json.load(sys.stdin)]))
