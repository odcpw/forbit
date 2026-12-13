"""Forced photometry on unWISE AllWISE coadds. Same exposures, independent reduction."""

import gzip
import io
import math
import tarfile
from urllib.parse import urlencode

import numpy as np
from anomalies import number
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from scipy.optimize import least_squares

# Vega zero points in Jy, 2MASS and WISE explanatory supplements.
ZERO = np.array([1594.0, 1024.0, 666.7, 309.540, 171.787, 31.674, 8.363])
WAVE = np.array([1.235, 1.662, 2.159, 3.4, 4.6, 12.0, 22.0])


def forced_profile(image, r, dx, dy, invvar, counts, scale):
    """Fixed W3 location and width, independent of the fitted image centroid."""
    use = r <= 5
    weight = invvar[use]
    if (
        not np.all(np.isfinite(weight) & (weight > 0))
        or not np.all(np.isfinite(counts[use]) & (counts[use] >= 2))
        or not np.all(np.isfinite(image[use]))
    ):
        return None
    # Fit a normalized 6.5-arcsec Gaussian and a local tilted sky together.
    psf = np.exp(-0.5 * (r[use] * scale * 2.355 / 6.5) ** 2)
    design = np.column_stack((psf / psf.sum(), np.ones(len(psf)), dx[use], dy[use]))
    root = np.sqrt(weight)
    coeff, _, rank, _ = np.linalg.lstsq(
        design * root[:, None], image[use] * root, rcond=None
    )
    return float(coeff[0]) if rank == 4 else None


def centroid(dx, dy, values, width):
    """Fit a free Gaussian only for registration. Reject unresolved or clipped fits."""
    span = np.ptp(values)
    if not span > 0:
        return None, "flat"
    z = (values - np.median(values)) / span

    def residual(p):
        sky, amp, x, y, sigma = p
        return sky + amp * np.exp(-((dx - x) ** 2 + (dy - y) ** 2) / (2 * sigma**2)) - z

    # A displaced neighbor can trap a fit initialized at the catalogue position.
    peak = np.argmax(z)
    starts = [(0.0, 0.0), (np.clip(dx[peak], -2.9, 2.9), np.clip(dy[peak], -2.9, 2.9))]
    fits = [
        least_squares(
            residual,
            [0, 1, x, y, width],
            x_scale="jac",
            max_nfev=160,
            bounds=([-np.inf, 0, -3, -3, 0.6], [np.inf, np.inf, 3, 3, 3]),
        )
        for x, y in starts
    ]
    best = min(fits, key=lambda fit: fit.cost)
    if not best.success:
        return None, "unconverged"
    if np.any(best.active_mask) or np.linalg.matrix_rank(best.jac) < 5:
        return None, "unconstrained"
    if any(
        f.cost <= 1.01 * best.cost and np.linalg.norm(f.x[2:4] - best.x[2:4]) > 0.5
        for f in fits
    ):
        return None, "ambiguous"
    return best.x[2:], "fitted"


def measure(image, hdr, row, band, support=None):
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
    profiles = []
    for i in range(-3, 4):
        for j in range(-3, 4):
            if np.hypot(i, j) < 2:
                continue
            cx, cy = x + 10 * i, y + 10 * j
            if min(cx, cy, image.shape[1] - 1 - cx, image.shape[0] - 1 - cy) < 13:
                continue
            distance = np.hypot(xx - cx, yy - cy)
            random = aperture(distance, radius)
            if np.isfinite(random):
                checks.append(random)
            if support is not None:
                v = forced_profile(
                    image, distance, xx - cx, yy - cy, *support, scale.mean()
                )
                if v is not None:
                    profiles.append(v)
    if len(checks) < 20:
        raise ValueError("Insufficient sky apertures")
    center = np.median(checks)
    error = 1.4826 * np.median(abs(np.array(checks) - center))
    if not error > 0:
        raise ValueError("Invalid sky scatter")
    # A free centroid supplies a confusion diagnostic only. Flux stays fixed on target.
    mask = r < radius + 1
    dx, dy, z = xx[mask] - x, yy[mask] - y, image[mask]

    fit, status = centroid(dx, dy, z, 1.7 if band == 4 else 1.0)
    factor = ZERO[band + 2] * 1e3 * 10 ** (-0.4 * hdr["MAGZP"])
    result = dict(
        centroid_status=status,
        centroid=None,
        offset_arcsec=None,
        fwhm_arcsec=None,
        flux_mjy=float((source - center) * factor),
        sigma_mjy=float(error * factor),
        sky_snr=round(float((source - center) / error), 2),
        sky_count=len(checks),
        radius_pixels=radius,
        wide_mjy=round(aperture(r, radius + 1) * factor, 4),
    )
    if fit is not None:
        ra, dec = wcs.pixel_to_world_values(x + fit[0], y + fit[1])
        result.update(
            centroid=dict(ra=float(ra), dec=float(dec)),
            offset_arcsec=round(float(np.hypot(*fit[:2]) * scale.mean()), 3),
            fwhm_arcsec=round(float(fit[2] * 2.355 * scale.mean()), 2),
        )
    if band in (1, 3):
        # Display-only linear pixel values. Never feed the thumbnail into a fit.
        ix, iy = round(float(x)), round(float(y))
        result["stamp"] = dict(
            pixels=image[iy - 8 : iy + 9, ix - 8 : ix + 9].tolist(),
            x=float(x - ix + 8),
            y=float(y - iy + 8),
            centroid_x=float(x - ix + 8 + fit[0]) if fit is not None else None,
            centroid_y=float(y - iy + 8 + fit[1]) if fit is not None else None,
        )
    if support is not None:
        value = forced_profile(image, r, xx - x, yy - y, *support, scale.mean())
        if value is not None and len(profiles) >= 20:
            center = np.median(profiles)
            scatter = 1.4826 * np.median(np.abs(profiles - center))
            if scatter > 0:
                result["profile"] = dict(
                    flux_mjy=float((value - center) * factor),
                    sigma_mjy=float(scatter * factor),
                    sky_count=len(profiles),
                    min_exposures=int(support[1][r <= 5].min()),
                )
    return result


def extract(data, row):
    tiles = {}
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tar:
        members = {m.name: m for m in tar}

        def plane(name):
            m = members[name]
            if not m.isfile() or m.size > 1024**2:
                raise ValueError("Invalid FITS member")
            raw = tar.extractfile(m).read()
            if name.endswith(".gz"):
                with gzip.GzipFile(fileobj=io.BytesIO(raw)) as z:
                    raw = z.read(1024**2 + 1)
            if len(raw) > 1024**2:
                raise ValueError("Oversize FITS plane")
            with fits.open(io.BytesIO(raw)) as hd:
                return hd[0].data.astype(float), hd[0].header

        for name in sorted(members):
            for b in range(1, 5):
                suffix = f"-w{b}-img-m.fits"
                if not name.endswith(suffix):
                    continue
                tile = name.removesuffix(suffix)
                image, hdr = plane(name)
                support = []
                if b == 3:
                    for kind in ("invvar", "n"):
                        aux = f"{tile}-w3-{kind}-m.fits.gz"
                        if aux not in members:
                            break
                        array, other = plane(aux)
                        if array.shape != image.shape or not WCS(hdr).wcs.compare(
                            WCS(other).wcs
                        ):
                            raise ValueError("Misaligned W3 coverage")
                        support.append(array)
                try:
                    result = measure(
                        image, hdr, row, b, support if len(support) == 2 else None
                    )
                except ValueError as exc:
                    if "outside cutout" in str(exc):
                        continue
                    raise
                tiles.setdefault(tile, {})[f"W{b}"] = dict(result, file=name)
    # Never mix bands across tiles or select the most significant excess.
    complete = [v for v in tiles.values() if len(v) == 4]
    if not complete:
        raise ValueError("Missing complete unWISE tile")
    return complete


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
    temperatures = np.arange(2200, 10001, 25)
    spectra = planck(temperatures[:, None])

    def continuum(keep):
        m = spectra[:, keep]
        w = sigma[keep] ** -2
        norm = (m**2) @ w
        scale = (m @ (w * flux[keep])) / norm
        loss = np.sum(w * (m * scale[:, None] - flux[keep]) ** 2, axis=1)
        i = loss.argmin()
        # Profile both temperature and amplitude inside a fixed Δχ² envelope.
        room = loss[i] + 4 - loss
        valid = room >= 0
        upper = spectra[valid, 5] * (scale[valid] + np.sqrt(room[valid] / norm[valid]))
        return (
            float(loss[i]),
            int(temperatures[i]),
            spectra[i] * scale[i],
            float(max(upper)),
        )

    anchors = np.arange(5)
    chi, t, stellar, upper = continuum(anchors)
    omit = {
        name: continuum(np.delete(anchors, i))[3]
        for i, name in enumerate(("J", "H", "Ks", "W1", "W2"))
    }
    conservative = max(upper, *omit.values())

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
        upper_w3_mjy=upper,
        omitted_anchor_upper_mjy=omit,
        robust_margin_sigma=round(float((flux[5] - conservative) / sigma[5]), 2),
        w3_margin_sigma=round(float((flux[5] - upper) / sigma[5]), 2),
        dust_grid_k=fit[1] if fit[2] > 0 else None,
        dust_w3_mjy=fit[2],
        dust_chi2=round(fit[0], 2),
    )


def analyze(row, lab, refs):
    url = "https://unwise.me/cutout_fits?" + urlencode(
        dict(version="allwise", ra=row["ra"], dec=row["dec"], size=91, bands=1234)
    )
    tiles = extract(lab.fetch(refs, url), row)
    bands = tiles[0]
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
        or len(stars[0]["ph_qual"]) != 3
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
        elif fit["robust_margin_sigma"] < 5:
            holds.append("W3 excess depends on a single continuum band")
    registration = []
    for tile in tiles:
        w1, w = tile["W1"], tile["W3"]
        for name, image in tile.items():
            if image["centroid"] is None:
                holds.append(f"{name} centroid {image['centroid_status']}")
        if (
            w["centroid"] is None
            or w["sky_snr"] < 7
            or w["offset_arcsec"] > 1.5
            or not 4.5 <= w["fwhm_arcsec"] <= 9
        ):
            holds.append("W3 image weak, displaced or extended")
        if abs(w["wide_mjy"] - w["flux_mjy"]) > max(
            3 * w["sigma_mjy"], 0.2 * abs(w["flux_mjy"])
        ):
            holds.append("W3 flux depends on aperture")
        if tile["W4"]["sky_snr"] < 5:
            holds.append("No secure W4 corroboration")
        offset = None
        if w1["centroid"] and w["centroid"]:
            offset = (
                SkyCoord(**w1["centroid"], unit="deg")
                .separation(SkyCoord(**w["centroid"], unit="deg"))
                .arcsec
            )
        diagnostic = dict(
            file=w["file"],
            relative_arcsec=round(float(offset), 3) if offset is not None else None,
            aperture_mjy=w["flux_mjy"],
            profile=w.get("profile"),
        )
        registration.append(diagnostic)
        if (
            offset is None
            or offset > 1.5
            or w1["sky_snr"] < 7
            or w1["offset_arcsec"] > 1.5
        ):
            holds.append("W1 and W3 positions require a blend check")
        profile = w.get("profile")
        if not profile:
            holds.append("Insufficient W3 coverage or sky controls")
            continue
        if abs(profile["flux_mjy"] - w["flux_mjy"]) > max(
            3 * math.hypot(profile["sigma_mjy"], w["sigma_mjy"]),
            0.2 * abs(w["flux_mjy"]),
        ):
            holds.append("W3 profile and aperture disagree")
        if fit:
            limit = max(fit["upper_w3_mjy"], *fit["omitted_anchor_upper_mjy"].values())
            diagnostic["profile_margin_sigma"] = round(
                (profile["flux_mjy"] - limit)
                / math.hypot(profile["sigma_mjy"], 0.10 * profile["flux_mjy"]),
                2,
            )
            if diagnostic["profile_margin_sigma"] < 5:
                holds.append("W3 excess not secure in the fixed profile")
    return dict(
        bands=bands,
        sed=fit,
        registration=registration,
        holds=list(dict.fromkeys(holds)),
        assumptions="Overlapping tiles and both flux estimates reuse WISE exposures. The fixed Gaussian and approximate blackbodies use empirical sky noise and a 10% SED floor. No extinction or bandpass correction. Independent imaging is still required.",
    )
