"""Forced photometry on unWISE AllWISE coadds. Same exposures, independent reduction."""

import io
import math
import tarfile
from urllib.parse import urlencode

from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
import numpy as np
from scipy.optimize import least_squares

from anomalies import number

# Vega zero points in Jy, 2MASS and WISE explanatory supplements.
ZERO = np.array([1594.0, 1024.0, 666.7, 309.540, 171.787, 31.674, 8.363])
WAVE = np.array([1.235, 1.662, 2.159, 3.4, 4.6, 12.0, 22.0])


def measure(image, hdr, row, band):
    wcs = WCS(hdr, naxis=2)
    x, y = wcs.world_to_pixel_values(number(row, "ra"), number(row, "dec"))
    scale = proj_plane_pixel_scales(wcs) * 3600
    if (
        not np.allclose(scale, 2.75, atol=0.03)
        or hdr["MAGZP"] != 22.5
        or not np.isfinite(x + y)
    ):
        raise ValueError("Unexpected unWISE calibration")
    if (
        image.ndim != 2
        or min(x, y, image.shape[1] - 1 - x, image.shape[0] - 1 - y) < 20
    ):
        raise ValueError("Position outside cutout")
    yy, xx = np.indices(image.shape)
    r = np.hypot(xx - x, yy - y)
    if not np.all(np.isfinite(image[r < 18])):
        raise ValueError("Incomplete target aperture")
    radius = 5 if band == 4 else 3.5

    def aperture(dist, rad):
        mask = dist <= rad
        sky = image[(dist >= 8) & (dist <= 13)]
        return float(image[mask].sum() - np.median(sky) * mask.sum())

    source = aperture(r, radius)
    checks = []
    for i in range(-3, 4):
        for j in range(-3, 4):
            if np.hypot(i, j) < 2:
                continue
            cx, cy = x + 10 * i, y + 10 * j
            if min(cx, cy, image.shape[1] - 1 - cx, image.shape[0] - 1 - cy) < 13:
                continue
            random = aperture(np.hypot(xx - cx, yy - cy), radius)
            if np.isfinite(random):
                checks.append(random)
    if len(checks) < 20:
        raise ValueError("Insufficient sky apertures")
    center = np.median(checks)
    error = 1.4826 * np.median(abs(np.array(checks) - center))
    if not error > 0:
        raise ValueError("Invalid sky scatter")
    # A free centroid supplies a confusion diagnostic only. Flux stays fixed on target.
    mask = r < radius + 1
    dx, dy, z = xx[mask] - x, yy[mask] - y, image[mask]

    def resid(p):
        return (
            p[0]
            + p[1] * np.exp(-((dx - p[2]) ** 2 + (dy - p[3]) ** 2) / (2 * p[4] ** 2))
            - z
        )

    fit = least_squares(
        resid,
        [np.median(z), np.ptp(z), 0.0, 0.0, 1.7 if band == 4 else 1.0],
        bounds=([-np.inf, 0, -3, -3, 0.6], [np.inf, np.inf, 3, 3, 3]),
    )
    if not fit.success:
        raise ValueError("Centroid did not converge")
    factor = ZERO[band + 2] * 1e3 * 10 ** (-0.4 * hdr["MAGZP"])
    return dict(
        flux_mjy=float((source - center) * factor),
        sigma_mjy=float(error * factor),
        sky_snr=round(float((source - center) / error), 2),
        sky_count=len(checks),
        offset_arcsec=round(float(np.hypot(*fit.x[2:4]) * scale.mean()), 3),
        fwhm_arcsec=round(float(fit.x[4] * 2.355 * scale.mean()), 2),
        radius_pixels=radius,
        wide_mjy=round(aperture(r, radius + 1) * factor, 4),
    )


def extract(data, row):
    out = {}
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tar:
        for m in tar:
            for b in range(1, 5):
                if not m.name.endswith(f"-w{b}-img-m.fits"):
                    continue
                if not m.isfile() or m.size > 1024**2:
                    raise ValueError("Invalid FITS member")
                with fits.open(io.BytesIO(tar.extractfile(m).read())) as hd:
                    try:
                        result = measure(hd[0].data.astype(float), hd[0].header, row, b)
                    except ValueError as exc:
                        if "outside cutout" in str(exc):
                            continue
                        raise
                    out.setdefault(f"W{b}", dict(result, file=m.name))
    if len(out) != 4:
        raise ValueError("Missing unWISE band")
    return out


def sed(star, bands):
    mags = np.array([number(star, f"{b}_m") for b in "jhk"])
    err = np.array([number(star, f"{b}_cmsig") for b in "jhk"])
    nir = 1000 * ZERO[:3] * 10 ** (-0.4 * mags)
    flux = np.r_[nir, [v["flux_mjy"] for v in bands]]
    sigma = np.hypot(
        np.r_[0.921 * err * nir, [v["sigma_mjy"] for v in bands]], 0.10 * abs(flux)
    )
    if not np.all(sigma > 0) or min(flux[:5]) <= 0:
        raise ValueError("Invalid SED anchor")

    def planck(temp):
        return WAVE**-3 / np.expm1(14387.77 / (WAVE * temp))

    # Only JHKs and W1/W2 constrain the stellar continuum. Profile over temperature.
    def star_model(temp):
        m = planck(temp)
        w = sigma[:5] ** -2
        return m * ((w * m[:5]) @ flux[:5]) / ((w * m[:5]) @ m[:5])

    def loss(m):
        return float(np.sum(((m[:5] - flux[:5]) / sigma[:5]) ** 2))

    grid = [(loss(star_model(t)), t, star_model(t)) for t in range(2200, 10001, 25)]
    chi, t, stellar = min(grid, key=lambda v: v[0])
    upper = max(m[5] for c, _, m in grid if c <= chi + 4)

    # A greybody-free blackbody component is descriptive only, even for a large improvement.
    def component(temp):
        m = planck(temp)
        m = m / m[5]
        w = sigma**-2
        amp = max(0, float((w * m) @ (flux - stellar) / ((w * m) @ m)))
        return float(np.sum(((flux - stellar - amp * m) / sigma) ** 2)), temp, amp

    fit = min(component(v) for v in range(70, 1001, 5))
    return dict(
        twomass=star["designation"],
        temperature_k=t,
        chi2_anchors=round(chi, 2),
        flux_mjy=flux.tolist(),
        sigma_mjy=sigma.tolist(),
        photosphere_mjy=stellar.tolist(),
        w3_margin_sigma=round(float((flux[5] - upper) / sigma[5]), 2),
        dust_grid_k=fit[1] if fit[2] > 0 else None,
        dust_w3_mjy=fit[2],
        dust_chi2=round(fit[0], 2),
    )


def analyze(row, lab, refs):
    url = "https://unwise.me/cutout_fits?" + urlencode(
        dict(version="allwise", ra=row["ra"], dec=row["dec"], size=91, bands=1234)
    )
    bands = extract(lab.fetch(refs, url), row)
    stars = lab.tap(
        refs,
        lab.IRSA,
        """SELECT TOP 10 designation,ra,dec,j_m,h_m,k_m,j_cmsig,h_cmsig,k_cmsig,ph_qual,cc_flg
        FROM fp_psc WHERE """
        + lab.cone(row, 5 / 3600),
        "designation j_m h_m k_m ph_qual cc_flg",
    )
    holds = []
    fit = None
    if (
        len(stars) != 1
        or stars[0]["cc_flg"] != "000"
        or any(s not in "ABC" for s in stars[0]["ph_qual"])
    ):
        holds.append("No unique clean 2MASS anchor")
    else:
        star = stars[0]
        dx = math.remainder(number(star, "ra") - number(row, "ra"), 360) * math.cos(
            math.radians(number(row, "dec"))
        )
        if math.hypot(dx, number(star, "dec") - number(row, "dec")) * 3600 > 2:
            holds.append("2MASS position uncertain")
        fit = sed(star, [bands[f"W{i}"] for i in range(1, 5)])
        if (
            fit["chi2_anchors"] > 12
            or fit["w3_margin_sigma"] < 5
            or fit["temperature_k"] in (2200, 10000)
        ):
            holds.append("Photosphere fit or W3 excess inconclusive")
    w3 = bands["W3"]
    if (
        w3["sky_snr"] < 7
        or w3["offset_arcsec"] > 1.5
        or not 4.5 <= w3["fwhm_arcsec"] <= 9
    ):
        holds.append("W3 image weak, displaced or extended")
    if abs(w3["wide_mjy"] - w3["flux_mjy"]) > max(
        3 * w3["sigma_mjy"], 0.2 * abs(w3["flux_mjy"])
    ):
        holds.append("W3 flux depends on aperture")
    if bands["W4"]["sky_snr"] < 5:
        holds.append("No secure W4 corroboration")
    return dict(
        bands=bands,
        sed=fit,
        holds=holds,
        assumptions="Same WISE exposures. Forced aperture flux, empirical sky noise, 10% SED floor. Approximate blackbodies, no extinction or bandpass correction. Independent imaging still required.",
    )
