"""Ground-truth side. No identity or distance is passed to the detector."""

from fetch import CACHE, target
from geometry import site, angles, basis, MU
import numpy as np
from bank import HOURS
from functools import lru_cache


def angle(v):
    a, b, c = map(float, v.split())
    return np.copysign(abs(a) + b / 60 + c / 3600, a)


def parse(p):
    rows = {}
    for line in p.read_text().splitlines()[3:]:
        fields = [v.strip() for v in line.split("|")]
        if len(fields) < 12 or not fields[0].isdigit():
            continue
        number = int(fields[0])
        try:
            mu = np.array([float(fields[8]), float(fields[9])])
            xy = np.array([15 * angle(fields[2]), angle(fields[3])])
            error = float(fields[6])
        except ValueError:
            continue
        if not (
            np.isfinite(error) and 0 <= error <= 1 and 10 < np.linalg.norm(mu) < 65
        ):
            continue
        if number in rows:
            raise ValueError("ambiguous number")
        rows[number] = (xy, mu)
    return rows


def pairs(key):
    before, after = [parse(CACHE / f"{key}{v}.txt") for v in [0, 3]]
    for k in sorted(before.keys() & after.keys()):
        a, b = after[k]
        x, y = before[k]
        # The four mock exposures use the local tangent rate over 2.68 hours.
        delta = (x - a + 180) % 360 - 180
        scale = np.cos(np.deg2rad([a[1], x[1]]))
        offset = delta * [3600 * scale[0], 3600]
        yield k, a, b, offset + HOURS[:, None] * y * [scale[0] / scale[1], 1]


@lru_cache(maxsize=8)
def distance_data(j):
    return site(np.r_[j + 3, j + 3 - 1 / 1440, j + 3 + 1 / 1440, j + HOURS / 24])


def circular(field, g):
    # Circular two-body trajectory with a random plane orientation.
    key, ra, dec, day = field
    z = distance_data(target(day))
    for _ in range(100):
        rho = g.uniform(17, 36)
        r = z[0] + rho * basis(ra + g.uniform(-1, 1), dec + g.uniform(-1, 1))[0]
        normal = np.array([0.0, -0.3977772, 0.9174821]) + g.normal(0, 0.12, 3)
        v = np.cross(normal, r)
        s = np.linalg.norm(r)
        v *= s / np.linalg.norm(v)
        dt = np.r_[0, -1 / 1440, 1 / 1440, HOURS / 24 - 3]
        t = np.sqrt(MU / s**3) * dt[:, None]
        coords = angles(r * np.cos(t) + v * np.sin(t) - z)
        delta = (coords - coords[0] + 180) % 360 - 180
        rel = delta * [3600 * np.cos(np.deg2rad(coords[0, 1])), 3600]
        mu = (rel[2] - rel[1]) * 30
        if 1 < np.linalg.norm(mu) < 8:
            return coords[0], mu, rel[3:]
    raise ValueError("synthetic speed")


def numbers(key):
    used = set()
    for v in (0, 3):
        for line in (CACHE / f"{key}{v}.txt").read_text().splitlines()[3:]:
            val = line.split("|")[0].strip()
            if val.isdigit():
                used.add(int(val))
    return used
