"""Mask, sky-project and difference PS1 warp pixels for a paired motion trial."""

import itertools
import warnings

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import distance_transform_edt, gaussian_filter


def frame(path, spec, expected):
    with fits.open(path, memmap=False) as product:
        product.verify("exception")
        hdr = product[0].header
        im = product[0].data.astype(np.float32)
    if (
        im.shape != (spec["width"],) * 2
        or hdr["TIMESYS"] != "TAI"
        or hdr["FPA.TELESCOPE"] != "PS1"
        or hdr["FPA.FILTER"].split(".")[0] != expected[1]
    ):
        raise ValueError("instrument mismatch")
    start = Time(hdr["MJD-OBS"], format="mjd", scale="tai")
    t = start + hdr["EXPTIME"] * 0.5 * u.s
    if (
        int(t.utc.mjd) != int(expected[0])
        or abs(start.utc.mjd - expected[0]) * 86400 > 5
    ):
        return "clock"
    seeing = hdr.get("CHIP.SEEING")
    if not 0 < hdr["EXPTIME"] < 300 or not seeing or not 1 < seeing < 10:
        return "profile"
    if np.isfinite(im).mean() < 0.4:
        return "masked"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        w = WCS(hdr)
    if not np.allclose(
        [s.value * 3600 for s in w.proj_plane_pixel_scales()], 0.25, atol=0.001
    ):
        raise ValueError("pixel scale disagreement")
    return (t.tai.mjd, w, im, seeing / 2.35482, hdr["EXPTIME"])


def choose(root, spec, receipts, loss):
    usable = []
    for row, rec in zip(spec["rows"], receipts, strict=True):
        f = frame(root / rec["file"], spec, row) if rec else "missing"
        if type(f) is str:
            loss[f] += 1
        else:
            usable.append((f, int(row[0])))
    selected = []
    for day in spec["dates"]:
        possible = []
        for tri in itertools.combinations((f for f, d in usable if d == day), 3):
            times = np.array([x[0] for x in tri])
            span = np.ptp(times)
            if np.diff(times).min() * 1440 >= 8 and span * 24 >= 0.5:
                possible.append((span, tri))
        if not possible:
            return None
        selected.extend(max(possible, key=lambda row: row[0])[1])
    return selected


def projection(center, frames):
    tangent = WCS(naxis=2)
    tangent.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    tangent.wcs.crval = center
    tangent.wcs.crpix = [1, 1]
    tangent.wcs.cdelt = [1 / 3600, 1 / 3600]
    tangent.wcs.radesys = "ICRS"

    def project(w, x):
        return np.stack(w.world_to_pixel(tangent.pixel_to_world(*x.T)), axis=-1)

    # A purely affine fit missed the 0.05-pixel tolerance on a wide warp.
    # Fit the local curvature, then verify at an independent, denser grid.
    training = np.array(list(itertools.product([-180, 0, 180], repeat=2)))
    x, y = training.T
    design = np.column_stack((np.ones(len(x)), x, y, x * x, x * y, y * y))
    coeff = np.linalg.lstsq(design, project(frames[0][1], training), rcond=None)[0]
    if np.linalg.norm(coeff[0] - np.array(frames[0][2].shape) / 2) > 3:
        raise ValueError("pointing disagreement")

    def pixels(points):
        a, b = np.moveaxis(points, -1, 0)
        lin = coeff[0] + points @ coeff[1:3]
        return lin + np.stack((a * a, a * b, b * b), axis=-1) @ coeff[3:]

    check = np.array(list(itertools.product(np.linspace(-205, 205, 6), repeat=2)))
    for f in frames:
        if not np.all(
            np.linalg.norm(project(f[1], check) - pixels(check), axis=1) < 0.001
        ):
            raise ValueError("warp misalignment")
    return pixels


def mad(x):
    m = np.median(x)
    s = 1.4826 * np.median(abs(x - m))
    if not np.isfinite(s) or s <= 0:
        raise ValueError("invalid scale")
    return s


def filter_frame(im, s):
    return gaussian_filter(im, s, truncate=3) - gaussian_filter(im, 5, truncate=3)


def reduce_frames(frames):
    filtered = []
    masks = []
    for _, _, im, s, _ in frames:
        valid = np.isfinite(im)
        safe = distance_transform_edt(np.pad(valid, 1))[1:-1, 1:-1] >= 18
        im[~valid] = 0
        response = filter_frame(im, s)
        filtered.append(response / mad(response[safe]))
        masks.append(safe)
    f = np.array(filtered)
    mask = np.array(masks)
    multiplicity = mask.sum(0)
    weights = np.reciprocal(np.maximum(multiplicity, 1).astype(np.float32))
    sky = (mask * f).sum(0) * weights
    resid = f - sky
    mask &= multiplicity >= 3
    if any(v.sum() < 500 for v in mask):
        return None
    scales = np.array([mad(r[m]) for r, m in zip(resid, mask, strict=True)])
    if not np.all(np.isfinite(resid)):
        raise ValueError("non-finite subtraction")
    return resid, mask, weights, scales


def add(scratch, j, uv, trail, s, peak):
    # Render an exposure-averaged Gaussian source in pixels, using the same spatial filter.
    x, y = np.rint(uv).astype(int)
    r = 34
    cols, rows = scratch.shape[2], scratch.shape[1]
    if x + r < 0 or x - r >= cols or y + r < 0 or y - r >= rows:
        return
    a, b = uv - [x, y]
    v, u = np.mgrid[-r : r + 1, -r : r + 1]
    psf = (
        sum(
            np.exp(
                -0.5
                * ((u - a - k * trail[0]) ** 2 + (v - b - k * trail[1]) ** 2)
                / s**2
            )
            for k in (-1 / 3, 0, 1 / 3)
        )
        / 3
    )
    response = filter_frame(psf, s)
    x0, x1 = max(0, x - r), min(cols, x + r + 1)
    y0, y1 = max(0, y - r), min(rows, y + r + 1)
    scratch[j, y0:y1, x0:x1] += (
        peak
        * response[y0 - y + r : y1 - y + r, x0 - x + r : x1 - x + r]
        / response.max()
    )
