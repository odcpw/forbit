"""Development replay on nine spent ZTF frames. No blind or station entry point."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates

ROOT = Path(__file__).resolve().parent
PREVIOUS = ROOT.parents[1] / "round-three" / "motion"
sys.path.insert(0, str(PREVIOUS))
from geometry import MU, D, angles, basis, site, tangent

ANCHOR = 2459281.8
BUDGET = 1681
CACHE = Path(
    os.environ.get("MOTION2_CACHE", Path.home() / ".cache/forbit-round2-motion")
)
GROUPS = ("blank", "flare", "one_night", "broken", "faint", "medium", "bright")
METHODS = ("split", "sum", "balanced", "linked")
COLUMNS = ("score", "arcsec")
EVALUATE = 120
CALIBRATE = 120


def sigma(x):
    return 1.4826 * np.nanmedian(abs(x - np.nanmedian(x)))


def images(manifest, center, half, fetch):
    """As in round three, apply the within-night temporal projection before tracking."""
    y, x = np.mgrid[-half : half + 1, -half : half + 1]
    ra = center[0] + x / (3600 * np.cos(np.deg2rad(center[1])))
    dec = center[1] + y / 3600
    frames, epochs, widths = [], [], []
    for name, entry in json.loads(manifest.read_bytes()).items():
        path = CACHE / name
        if fetch and not path.exists():
            CACHE.mkdir(exist_ok=True, parents=True)
            body = subprocess.check_output(
                [
                    "curl",
                    "-fsSL",
                    "--max-time",
                    "90",
                    "--max-filesize",
                    "20000000",
                    entry["url"],
                ]
            )
            if hashlib.sha256(body).hexdigest() != entry["sha256"]:
                raise ValueError("archive returned different content")
            with path.open("xb") as stream:
                stream.write(body)
        if hashlib.sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
            raise ValueError("input changed " + name)
        raw, h = fits.getdata(path, header=True)
        epochs.append(h["OBSJD"] + h["EXPTIME"] / 172800)
        widths.append(np.hypot(h["SEEING"] / 2.355, 1.15))
        u, v = WCS(h).world_to_pixel_values(ra, dec)
        m = gaussian_filter(
            map_coordinates(raw.astype(float), [v, u], order=1, cval=np.nan), 1.15
        )
        frames.append((m - np.nanmedian(m)) / sigma(m))
    f = np.stack(frames)
    f[:, f.min(0) > 5] = np.nan
    f -= f.mean(0)
    scale = np.array([sigma(a) for a in f])
    if not np.all(np.isfinite(scale) & (scale > 0)):
        raise ValueError("bad frame")
    return f / scale[:, None, None], scale, np.array(widths), np.array(epochs)


def ephemeris(first, second):
    epochs = np.r_[first[3], second[3]]
    if (
        len(epochs) != 9
        or np.any(np.diff(epochs) <= 0)
        or np.any(np.floor(epochs + 0.5) != np.repeat([2459276, 2459279], [5, 4]))
    ):
        raise ValueError("invalid observation times")
    xyz = site(np.r_[ANCHOR, ANCHOR - 1 / 1440, ANCHOR + 1 / 1440, epochs])
    return xyz[0], (xyz[2] - xyz[1]) * 720, xyz[3:], epochs - ANCHOR


def orbit(g, eph, slow):
    """An off-grid heliocentric state. Integrate with many small velocity Verlet steps."""
    pos, speed, obs, dt = eph
    center = np.array([170.6, 4.3]) + g.uniform(-1, 1, 2)
    b = basis(*center)
    distance = g.uniform(17, 36) if slow else g.uniform(1.2, 2.25)
    x = pos + distance * b[0]
    pole = np.array([0.0, -0.3977772, 0.9174821]) + g.normal(0, 0.12, 3)
    axis = np.cross(pole, x)
    r = np.linalg.norm(x)
    v = np.sqrt(MU / r) * (
        axis / np.linalg.norm(axis) * g.uniform(0.9, 1.1)
        + x / r * g.uniform(-0.13, 0.13)
    )
    velocity = b[1:] @ (v - speed) * (D / 24 / distance)
    h = dt[:, None] / 32
    a = -MU * x / r**3
    for _ in range(32):
        x = x + h * v + 0.5 * h**2 * a
        new = -MU * x / np.linalg.norm(x, axis=-1, keepdims=True) ** 3
        v = v + 0.5 * h * (new + a)
        a = new
    anchor = center + g.normal(0, 0.15, 2) / [
        3600 * np.cos(np.deg2rad(center[1])),
        3600,
    ]
    rate = velocity + g.normal(0, 0.08, 2)
    return anchor, rate, tangent(angles(x - obs), anchor)


def trajectories(anchor, rate, eph):
    """Same 1,681 range, radial speed and angular-rate hypotheses for both nights."""
    pos, speed, obs, dt = eph
    b = basis(*anchor)
    g = np.random.default_rng(98177)
    slow = np.linalg.norm(rate) <= 8
    rho = g.uniform(12, 50, BUDGET) if slow else g.uniform(0.85, 3.35, BUDGET)
    rho = rho[:, None]
    dr = g.normal(0, 0.001 if slow else 0.003, (BUDGET, 1))
    angular = rate + g.normal(0, 0.08, (BUDGET, 2))
    x = pos + rho * b[0]
    v = speed + rho * (angular @ b[1:]) * (24 / D) + dr * b[0]
    t = dt[None, :, None]
    mid = x[:, None] + 0.5 * t * v[:, None]
    a = -MU * mid / np.linalg.norm(mid, axis=-1, keepdims=True) ** 3
    return tangent(angles(x[:, None] + t * v[:, None] + 0.5 * t**2 * a - obs), anchor)


def samples(images, coords, trial, truth, flux):
    """Place a source in a spent image and apply the same temporal projection to it."""
    frames, scale, widths, _ = images
    xx = trial - np.median(trial, axis=(0, 1)) + coords + frames.shape[-1] // 2
    # Translation cancels in the PSF term. Model flux after spatial smoothing.
    out = np.stack(
        [
            map_coordinates(f, p.T[::-1], order=1, cval=np.nan)
            for f, p in zip(frames, xx.transpose(1, 0, 2), strict=True)
        ]
    )
    if flux.any():
        dx = trial[:, :, None] - truth
        dsq = (dx**2).sum(-1)
        psf = np.exp(-0.5 * dsq / widths**2) * flux
        addition = np.diagonal(psf, axis1=1, axis2=2) - psf.mean(axis=2)
        out += addition.T / scale[:, None]
    return out


def search(bank, earlier, later):
    """Select peaks over the full common bank. No injected parameters here."""
    valid = np.isfinite(earlier).all(0) & np.isfinite(later).all(0)
    if not valid.any():
        return 0, [(None, None)] * len(METHODS)
    a, b = [
        np.where(valid, np.clip(x, -5, 5).sum(0) / np.sqrt(len(x)), -np.inf)
        for x in (earlier, later)
    ]
    i, j = np.argmax(a), np.argmax(b)
    result = [(min(a[i], b[j]), (i, j))]
    for score in ((a + b) / np.sqrt(2), np.minimum(a, b)):
        k = np.argmax(score)
        result.append((score[k], (k, k)))
    # Link the two independently selected peaks to a physical trajectory where possible.
    split = np.vstack([bank[i, :5], bank[j, 5:]])
    fit = np.linalg.norm(bank - split, axis=2).max(1)
    k = np.argmin(np.where(valid, fit, np.inf))
    result.append((min(a[i], b[j]), (k, k)) if fit[k] <= 3 else (None, None))
    return int(valid.sum()), result


def run(first, second, seed, n, groups):
    eph = ephemeris(first, second)
    g = np.random.default_rng(seed)
    for case in range(n):
        slow = case % 2
        anchor, rate, truth = orbit(g, eph, slow)
        bank = trajectories(anchor, rate, eph)
        centers = (g.uniform([-30, -95], [30, 95]), g.uniform(-580, 580, 2))
        # Preserve the same pixels, masks, trajectory and colours across intervention arms.
        fluctuation = np.exp(g.normal(0, 0.12, 9))
        for group in groups:
            offset = truth.copy()
            if group == "broken":
                offset[5:] += g.choice([-18.0, 18.0], size=2)
            level = {
                "blank": 0.0,
                "flare": 0.0,
                "one_night": 5.0,
                "broken": 3.5,
                "faint": 2.5,
                "medium": 3.5,
                "bright": 5.0,
            }[group]
            flux = level * fluctuation
            if group == "flare":
                flux[g.integers(9)] = 20.0
            if group == "one_night":
                flux[slice(0, 5) if g.integers(2) else slice(5, None)] = 0.0
            args = [
                (first, centers[0], slice(0, 5)),
                (second, centers[1], slice(5, None)),
            ]
            data = [
                samples(frame, xy, bank[:, s], offset[s], flux[s])
                for frame, xy, s in args
            ]
            valid, results = search(bank, *data)
            err = np.linalg.norm(bank - truth, axis=2)
            ok = np.isfinite(np.vstack(data)).all(0)
            coverage = bool(((err.max(1) <= 3) & ok).any())
            row = [case, "slow" if slow else "fast", group, valid, coverage]
            for score, picks in results:
                distance = None
                if group in GROUPS[4:] and picks:
                    i, j = picks
                    distance = round(float(max(err[i, :5].max(), err[j, 5:].max())), 5)
                row.extend(
                    [None if score is None else round(float(score), 6), distance]
                )
            yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="fetch missing images")
    options = parser.parse_args()
    first = images(ROOT / "extra.json", (171.812, 3.72), 166, options.fetch)
    second = images(PREVIOUS / "images.json", (171.26, 4.04), 780, options.fetch)
    keys = ["case", "family", "group", "valid", "covered"]
    data = {
        "columns": keys + [f"{m}_{col}" for m in METHODS for col in COLUMNS],
        "calibration": list(run(first, second, 43022, CALIBRATE, GROUPS[:4])),
        "evaluation": list(run(first, second, 43023, EVALUATE, GROUPS)),
    }
    print(json.dumps(data, allow_nan=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
