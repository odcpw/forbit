"""Compute local candidate associations from MPCORB. Never overwrite a catalogue check."""

import ctypes
import gzip
import hashlib
import math
import os
from pathlib import Path
import numpy as np
from astropy.coordinates import get_body_barycentric as position, EarthLocation
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
HOME = Path(os.getenv("FORBIT_HOME", Path.home() / ".local/share/forbit"))
S = HOME / "station"
DIR = S / "asteroids"
AU = 149597870.7
MU = 0.0002959122082855911
AS = 180 * 3600 / np.pi
GM = (
    np.array(
        [
            22031.868551,
            324858.592,
            398600.435507,
            4902.800118,
            42828.375816,
            126712764.1,
            37940584.8418,
            5794556.4,
            6836527.10058,
        ]
    )
    * 86400**2
    / AU**3
)
BODIES = "mercury venus earth moon mars jupiter saturn uranus neptune".split()
SITES = {
    "ZTF": (243.14022, 0.83632, 0.546875),
    "Rubin": (289.25058, 0.86498, -0.500958),
}


def ensure(ok, why):
    if not ok:
        raise ValueError(why)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def xyz(body, t):
    return position(body, t, ephemeris="builtin").xyz.to_value("au").T


def observer(feed, jd):
    # MPC longitude, rho cos(phi'), rho sin(phi') in Earth equatorial radii.
    lon, r, z = SITES[feed]
    lon = np.deg2rad(lon)
    loc = EarthLocation.from_geocentric(
        *(6378.137 * np.array([r * np.cos(lon), r * np.sin(lon), z])), unit="km"
    )
    t = Time(jd, format="jd", scale="utc")
    return np.c_[
        xyz("earth", t)
        - xyz("sun", t)
        + loc.get_gcrs_posvel(t)[0].xyz.to_value("au").T,
        t.tdb.jd,
    ]


def integrate(state, start, stop, dt, lib):
    n = max(1, math.ceil(abs(stop - start) / dt))
    t = Time(np.linspace(start, stop, 2 * n + 1), format="jd", scale="tdb")
    sun = xyz("sun", t)
    positions = np.stack([xyz(b, t) - sun for b in BODIES], axis=1)
    indirect = -(
        positions * (GM / np.linalg.norm(positions, axis=2) ** 3)[:, :, None]
    ).sum(axis=1)
    values = np.concatenate(
        [np.broadcast_to(GM, positions.shape[:2])[:, :, None], positions], axis=2
    )
    a = np.ascontiguousarray(
        np.c_[values.reshape(len(t), 36), indirect], dtype=np.float64
    )
    ensure(
        state.shape == (len(state), 6)
        and state.dtype == np.float64
        and state.flags.c_contiguous
        and state.flags.writeable
        and a.shape == (2 * n + 1, 39),
        "state layout",
    )
    solve = ctypes.CDLL(str(lib.resolve())).advance
    ptr = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")
    solve.argtypes = [ctypes.c_int, ptr, ctypes.c_int, ctypes.c_double, ptr]
    solve.restype = None
    solve(len(state), state, n, (stop - start) / n, a)
    ensure(np.isfinite(state).all(), "integration divergence")


def elements(path):
    import collections

    with gzip.open(path) as f:
        lines = [
            line[:103]
            for line in f
            if len(line) >= 170
            and line[20:21] in (b"I", b"J", b"K")
            and line[21:23].isdigit()
        ]
    mode, n = collections.Counter(line[20:25] for line in lines).most_common(1)[0]
    ensure(n > 1000000 and mode[:1] == b"K", "unexpected orbit file")
    epoch = Time(
        f"20{mode[1:3].decode()}-{int(mode[3:4], 36):02d}-{int(mode[4:5], 36):02d}",
        scale="tt",
    ).tdb.jd
    dtype = {
        "names": ["id", "epoch", "M", "arg", "node", "i", "e", "a"],
        "formats": ["S7", "S5", "S9", "S9", "S9", "S9", "S9", "S11"],
        "offsets": [0, 20, 26, 37, 48, 59, 70, 92],
        "itemsize": 103,
    }
    x = np.frombuffer(b"".join(lines), dtype=dtype)
    total = len(x)
    x = x[x["epoch"] == mode]
    arr = np.array([x[k].astype(float) for k in ("M", "arg", "node", "i", "e", "a")])
    good = (
        np.isfinite(arr).all(axis=0)
        & (arr[4] >= 0)
        & (arr[4] < 1)
        & (arr[5] * (1 - arr[4]) > 0.05)
    )
    ids = np.char.strip(x["id"][good])
    m, w, node, inc, e, a = arr[:, good]
    del lines, x, arr
    m, w, node, inc = map(np.deg2rad, (m, w, node, inc))
    E = m + 0.85 * e * np.sign(np.sin(m))
    for _ in range(12):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    ensure(np.max(abs(E - e * np.sin(E) - m)) < 1e-10, "Kepler equation")
    k = np.sqrt(1 - e * e)
    g = np.sqrt(MU / a) / (1 - e * np.cos(E))
    eps = np.deg2rad(23.439291111)

    def rotate(x, y):
        p, q = x * np.cos(w) - y * np.sin(w), x * np.sin(w) + y * np.cos(w)
        X = p * np.cos(node) - q * np.cos(inc) * np.sin(node)
        Y = p * np.sin(node) + q * np.cos(inc) * np.cos(node)
        Z = q * np.sin(inc)
        return np.c_[
            X, Y * np.cos(eps) - Z * np.sin(eps), Y * np.sin(eps) + Z * np.cos(eps)
        ]

    state = np.c_[
        rotate(a * (np.cos(E) - e), a * k * np.sin(E)),
        rotate(-g * np.sin(E), g * k * np.cos(E)),
    ]
    # Resolve short dynamical timescales near perihelion, where two-day
    # steps can distort a perfectly usable orbit. Group once for contiguous
    # integration. The slowest step applies to most of the catalogue.
    band = np.searchsorted([0.125, 0.32, 0.8], a * (1 - e))
    order = np.argsort(band, kind="stable")
    return ids[order], state[order], epoch, total, np.bincount(band, minlength=4)


def advance(state, start, stop, lib, counts, ceiling):
    ensure(
        len(counts) == 4 and sum(counts) == len(state) and min(counts) >= 0,
        "bad orbit bins",
    )
    offset = 0
    for size, step in zip(counts, (1 / 32, 1 / 8, 1 / 2, 2), strict=True):
        if size:
            integrate(
                state[offset : offset + size], start, stop, min(step, ceiling), lib
            )
        offset += size


def prepare(path, lib, center):
    source = sha(path)
    out = DIR / "state.npz"
    recipe = hashlib.sha256(
        (source + sha(lib) + sha(Path(__file__))).encode()
    ).hexdigest()
    if out.exists():
        with np.load(out, allow_pickle=False) as z:
            if str(z["recipe"]) == recipe and abs(float(z["center"]) - center) < 3:
                return (
                    z["ids"],
                    z["state"],
                    float(z["center"]),
                    source,
                    int(z["total"]),
                    z["counts"],
                )
    ids, state, epoch, total, counts = elements(path)
    ensure(abs(center - epoch) < 400, "orbital epoch stale")
    print("Common epoch", epoch, "using", len(ids), "of", total, flush=True)
    advance(state, epoch, center, lib, counts, 2.0)
    with (DIR / "state.tmp").open("wb") as f:
        np.savez(
            f,
            state=state,
            ids=ids,
            center=center,
            recipe=recipe,
            total=total,
            counts=counts,
        )
    os.replace(DIR / "state.tmp", out)
    return ids, state, center, source, total, counts
