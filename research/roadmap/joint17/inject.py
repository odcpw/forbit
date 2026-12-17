"""Operator only. Paired flux injections on real Kepler observation times."""

import argparse
import io
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
from enroll import HERE, key, observed, read, sha, verify, write

ARMS = ("untouched", "pure", "faint", "strong", "variable", "long", "offset")
BANDS = ((2, 4), (5, 15), (16, 32), (33, 64))
CADENCE = 0.0204336
FIELDS = ("TIME", "PSF_FLAT_FLUX", "PSF_FLAT_FLUX_ERR", "SAP_FLUX", "QUARTER")
RADIUS, WEIGHT = np.polynomial.legendre.leggauss(32)


def blocked(z, k, u, v):
    """Fraction of a quadratic limb-darkened disk covered at projected separation z."""
    z = np.asarray(z, dtype=float)
    r0 = np.maximum(k - z, 0)
    mu = np.sqrt(1 - r0**2)
    core = (1 - u - v) * r0**2 + 2 * (u + 2 * v) * (1 - mu**3) / 3 - v * (1 - mu**4) / 2
    lo, hi = np.minimum(abs(z - k), 1), np.minimum(z + k, 1)
    # A sine substitution smooths the partial-ring contact singularities.
    a = RADIUS * np.pi / 2
    r = lo[..., None] + (hi - lo)[..., None] * (1 + np.sin(a)) / 2
    dr = (hi - lo)[..., None] * np.pi / 4 * np.cos(a)
    den = np.maximum(2 * z[..., None] * r, 1e-40)
    theta = np.arccos(np.clip((r**2 + z[..., None] ** 2 - k**2) / den, -1, 1))
    x = 1 - np.sqrt(np.maximum(1 - r**2, 0))
    rings = np.sum(
        WEIGHT * dr * 2 * r * theta / np.pi * (1 - u * x - v * x * x), axis=-1
    )
    return (core + rings) / (1 - u / 3 - v / 6)


def render(t, period, epoch, width, shape, timing):
    k, b, u, v = shape
    amplitude, cycle, phase = timing
    s = np.linspace(0, 1, 1025)
    z = np.sqrt(b * b + s * s * ((1 + k) ** 2 - b * b))
    flux = blocked(z, k, u, v)
    template = flux / flux[0]
    base = epoch + period * np.rint((t - epoch) / period)
    delta = t - base - amplitude * np.sin(2 * np.pi * base / cycle + phase)
    inside = abs(delta) < (width + CADENCE) / 2
    values = np.zeros_like(t)
    grid = delta[inside, None] + CADENCE * np.arange(-5, 6) / 11
    values[inside] = np.interp(2 * abs(grid) / width, s, template, right=0).mean(axis=1)
    return values, float(flux[0])


def draw(t, index, rng):
    lo, hi = BANDS[index % 4]
    jitter = (index // 4) % 2
    n = int(rng.integers(lo, hi + 1))
    u = rng.uniform
    p = u(61, 100)
    h = u(0, p)
    d = u(0.085, 0.14)
    depth = np.exp(u(np.log(0.002), np.log(0.016)))
    w = d * u(0.9, 1.1)

    def geometry(a, b):
        return u(a, b), u(0, 0.65), u(0.20, 0.50), u(0.05, 0.25)

    def shifts(scale):
        return jitter * d * u(0, scale), u(200, 900), u(0, 2 * np.pi)

    sh, st = geometry(0.215, 0.30), shifts(0.08)
    short, a = render(t, p / n, h, d, sh, st)
    off, _ = render(t, p / n, h + 0.31 * p / n, d, sh, st)
    long, b = render(
        t,
        p,
        h + jitter * d * u(-0.08, 0.08),
        d * u(0.75, 1.25),
        geometry(0.17, 0.225),
        shifts(0.15),
    )
    if depth / a + depth / b > 1:
        raise ValueError("unphysical additive dilution")
    variable = short * (
        1 + 0.08 * np.sin(t * 2 * np.pi / u(200, 900) + u(0, 2 * np.pi))
    )
    signals = (
        0.0,
        short,
        short + 0.10 * long,
        short + 0.50 * long,
        variable,
        long,
        off + long,
    )
    return [depth * x for x in signals], {
        "n": n,
        "timing": jitter,
        "p": p,
        "h": h,
        "width": d,
        "proposed": w,
        "depth": depth,
    }


def build(job):
    index, k, seed, src, folder, expected = job
    tokens = {arm: key(seed, f"token/{arm}/{k}") for arm in ARMS}
    inputs = None
    if expected is not None:
        if sha(src) != expected:
            raise ValueError("changed acquired input")
        if observed(src, k) is not None:
            with fits.open(io.BytesIO(src.read_bytes()), memmap=False) as hd:
                data = hd[1].data
                good = (data["SAP_QUALITY"] == 0) & (data["FLATTEN_MASK"] == 0)
                inputs = [np.array(data[f][good], dtype=float) for f in FIELDS]
    t = inputs[0] if inputs else np.array([], float)
    signals, truth = draw(
        t, index, np.random.default_rng(int(key(seed, "scene/" + k), 16))
    )
    truth["tokens"] = tokens
    tasks = {}
    for token, sig in zip(tokens.values(), signals, strict=True):
        tasks[token] = None
        if inputs is None:
            continue
        t, y, e, sap, q = inputs
        p = folder / (token + ".npz")
        if p.exists():
            raise FileExistsError(p)
        np.savez(
            p,
            t=t,
            y=y * (1 - sig),
            e=e,
            sap=sap * (1 - sig),
            q=q.astype(np.int16),
            clock=np.array([truth["p"], truth["h"], truth["proposed"]]),
        )
        tasks[token] = sha(p)
    return truth, tasks


def prepare(w):
    from integrity import check

    check()
    chosen = verify(w)
    acquisition = read(w / "acquisition.json")
    seed = (w / "seed").read_bytes()
    packet = w / "packet"
    packet.mkdir(mode=0o700)
    jobs = [
        (i, k, seed, w / "cache" / (k + ".fits"), packet, digest)
        for i, (k, digest) in enumerate(zip(chosen, acquisition, strict=True))
    ]
    answers, tasks = [], {}
    with ProcessPoolExecutor(3) as pool:
        for truth, batch in pool.map(build, jobs):
            answers.append(truth)
            tasks.update(batch)
    write(w / "answers.json", answers)
    write(packet / "tasks.json", tasks)
    write(
        packet / "receipt.json",
        {
            "inputs": sha(w / "acquisition.json"),
            "lock": sha(HERE / "lock.json"),
            "tasks": sha(packet / "tasks.json"),
            "answers": sha(w / "answers.json"),
        },
    )
    print("Slots", len(tasks), "unavailable", sum(v is None for v in tasks.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", type=Path)
    prepare(parser.parse_args().path.resolve())
