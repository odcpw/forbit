"""Pair common real image backgrounds with independent hidden trajectories."""

import json, numpy as np
from scipy.ndimage import map_coordinates, gaussian_filter
from astropy.io import fits
from astropy.wcs import WCS
from bank import prediction, HALF, HOURS
from fetch import ROOT, FITS, sha


def sigma(a):
    return 1.4826 * np.nanmedian(abs(a - np.nanmedian(a)))


def background():
    profiles = []
    y, x = np.mgrid[-780:781, -780:781]
    ra = 171.26 + x / (3600 * np.cos(np.deg2rad(4.04)))
    dec = 4.04 + y / 3600
    for j, (name, meta) in enumerate(
        json.loads((ROOT / "images.json").read_bytes()).items()
    ):
        path = FITS / name
        if sha(path) != meta["sha256"]:
            raise ValueError("image changed")
        data, h = fits.getdata(path, header=True)
        if (
            abs((h["OBSJD"] - 2459278.85 + h["EXPTIME"] / 172800) * 24 - HOURS[j])
            > 1e-6
        ):
            raise ValueError("timestamp mismatch")
        u, v = WCS(h).world_to_pixel_values(ra, dec)
        frame = map_coordinates(data.astype(float), [v, u], order=1, cval=np.nan)
        m = gaussian_filter(frame, 1.15)
        profiles.append((m - np.nanmedian(m)) / sigma(m))
    p = np.stack(profiles)
    mask = (np.min(p, 0) > 5) | ~np.all(np.isfinite(p), axis=0)
    p[:, mask] = np.nan
    y = p - p.mean(axis=0)
    s = np.array([sigma(v) for v in y])
    return y / s[:, None, None], s


def scene(maps, jd, xy, mu, track, g, level):
    noise, scale = maps
    # No target position information enters the crop or any meta field.
    a = xy + g.normal(0, 0.15, 2) / [3600 * np.cos(np.deg2rad(xy[1])), 3600]
    v = mu + g.normal(0, 0.08, 2)
    fixed = prediction(jd, a, v, "fixed")
    base = np.rint(fixed).astype(int)
    origin = g.integers(205, len(noise[0]) - 205, size=2) - base[1]
    rel = (xy - a) * [3600 * np.cos(np.deg2rad(a[1])), 3600]
    truth = track * [np.cos(np.deg2rad(a[1])) / np.cos(np.deg2rad(xy[1])), 1] + rel
    patches = []
    for j, (cx, cy) in enumerate(base + origin):
        patch = noise[j, cy - HALF : cy + HALF + 1, cx - HALF : cx + HALF + 1].copy()
        if patch.shape != (2 * HALF + 1, 2 * HALF + 1):
            raise ValueError("crop footprint")
        if level:
            # An added point response and its negative copies in the temporal mean.
            for k, (x, y) in enumerate(truth + origin):
                xt = np.arange(-HALF, HALF + 1) + cx - x
                yt = np.arange(-HALF, HALF + 1) + cy - y
                width = [1.61, 1.64, 1.67, 1.90][k]
                psf = np.outer(
                    np.exp(-0.5 * (yt / width) ** 2), np.exp(-0.5 * (xt / width) ** 2)
                )
                patch += psf * level * ((j == k) - 0.25) / scale[j]
        patches.append(patch)
    return (
        np.array(patches, dtype="float32"),
        dict(jd=jd, xy=a.tolist(), mu=v.tolist(), base=base.tolist()),
        np.round(truth - fixed, 5).tolist(),
    )
