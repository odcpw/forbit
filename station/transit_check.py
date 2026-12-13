"""Re-extract two apertures and test a frozen ephemeris on unused TESS cadences."""

import csv
import io
import math
from zipfile import ZipFile

import numpy as np
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares, LombScargle
from astropy.wcs import WCS
from scipy.ndimage import median_filter


def compare(raw, lead, sector, used=None, *, detector=None):
    with ZipFile(io.BytesIO(raw)) as z:
        files = [f for f in z.infolist() if f.filename.lower().endswith(".fits")]
        if not 1 <= len(files) <= 16 or sum(f.file_size for f in files) > 96 * 1024**2:
            raise ValueError("Unexpected cutout archive")
        # A single position can fall on overlapping camera footprints. Never
        # choose a light curve by its depth or combine duplicate observations.
        matches = []
        for member in files:
            with z.open(member) as stream:
                hdr = fits.Header.fromfile(stream)
            if hdr.get("SECTOR") == sector and (
                detector is None or (hdr.get("CAMERA"), hdr.get("CCD")) == detector
            ):
                matches.append(member)
        if len(matches) != 1:
            return dict(status="No unique matching detector", matches=len(matches))
        with fits.open(io.BytesIO(z.read(matches[0]))) as h:
            if h[0].header["SECTOR"] != sector:
                raise ValueError("Different sector")
            x, y = map(
                float, WCS(h[2].header).world_to_pixel_values(lead["ra"], lead["dec"])
            )
            if not (2 < x < 6 and 2 < y < 6):
                raise ValueError("Off-center cutout")
            yy, xx = np.indices((9, 9))
            radius = np.hypot(xx - x, yy - y)
            d = h[1].data
            if d["FLUX"].shape[1:] != (9, 9):
                raise ValueError("Unexpected cutout size")
            ok = (
                (d["QUALITY"] == 0)
                & np.isfinite(d["TIME"])
                & np.isfinite(d["TIMECORR"])
            )
            t = d["TIME"][ok].copy()
            if used is not None:
                t -= d["TIMECORR"][ok]
            flux = np.array(d["FLUX"][ok], float)
    if len(t) < 100:
        return dict(status="Insufficient clean cadences", clean=len(t))
    # Mask every training cadence *before* estimating even the local continuum.
    if used is not None:
        used = np.sort(used)
        i = np.searchsorted(used, t)
        new = (abs(t - used[np.maximum(i - 1, 0)]) > 0.002) & (
            abs(t - used[np.minimum(i, len(used) - 1)]) > 0.002
        )
        t, flux = t[new], flux[new]
        if len(t) < 100:
            return dict(status="Insufficient unused cadences", unused=len(t))
    sky = np.nanmedian(flux[:, radius > 3], axis=1)
    light = np.column_stack(
        [(flux[:, radius <= r] - sky[:, None]).sum(axis=1) for r in (1.5, 2.25)]
    )
    if not np.all(np.nanmedian(light, axis=0) > 10):
        return dict(status="Weak source")
    good = np.isfinite(light).all(axis=1) & (light > 0).all(axis=1)
    t, light = t[good], light[good]
    if len(t) < 100 or np.any(np.diff(t) <= 0):
        return dict(status="Sparse or unordered cutout")
    width = min(1201, max(5, round(1.7 / np.median(np.diff(t))) | 1))
    y = light / median_filter(light, (width, 1), mode="nearest")
    if used is None:
        return history(t, y, lead)
    p, epoch = lead["period"], lead["epoch"]
    n = np.rint((t - epoch) / p)
    inside = abs(t - epoch - n * p) < lead["hours"] / 48
    result = dict(unused=len(t), windows=[], in_transit=int(inside.sum()))
    if (~inside).sum() < 60:
        return dict(result, status="No baseline")
    base = np.median(y[~inside], axis=0)
    for cycle in np.unique(n[inside]):
        k = inside & (n == cycle)
        if k.sum() >= 3:
            result["windows"].append(
                dict(
                    day=round(float(epoch + cycle * p), 6),
                    points=int(k.sum()),
                    depth_ppm=np.rint((base - np.median(y[k], axis=0)) * 1e6)
                    .astype(int)
                    .tolist(),
                )
            )
    if len(result["windows"]) < 2:
        return dict(result, status="Under two sampled events")
    depth = np.rint((base - np.median(y[inside], axis=0)) * 1e6).astype(int).tolist()
    result["depth_ppm"] = depth
    threshold = 0.4 * lead["depth_ppm"]
    consistent = sum(min(e["depth_ppm"]) >= threshold for e in result["windows"])
    repeated = (
        min(depth) >= threshold and consistent >= 2 and max(depth) < 2 * min(depth)
    )
    return dict(result, status="Depth repeated" if repeated else "Depth not recovered")


def history(t, y, lead):
    """Earlier sectors have accumulated timing uncertainty. Refit, never count as prediction."""
    bins = np.floor((t - t[0]) * 48)
    samples = np.array(
        [
            np.median(x, axis=0)
            for x in np.split(
                np.column_stack((t, y)), np.flatnonzero(np.diff(bins)) + 1
            )
        ]
    )
    x, flux, wide = samples.T
    if len(x) < 100 or np.ptp(x) < 3:
        return dict(status="Insufficient historical baseline")
    scan = LombScargle(x, flux)
    freq, power = scan.autopower(
        minimum_frequency=0.1, maximum_frequency=5, samples_per_peak=15
    )
    if not np.isfinite(power).all():
        return dict(status="No period estimate")
    model = BoxLeastSquares(x, flux)
    results = []
    for factor in (0.5, 1, 2):
        center = lead["period"] * factor
        if center < 0.25 or center > np.ptp(x) / 2:
            continue
        periods = np.linspace(0.97 * center, 1.03 * center, 201)
        fit = model.power(
            periods, min(0.12, lead["hours"] / 24, 0.18 * center), objective="snr"
        )
        k = fit.power.argmax()
        p, epoch, width = map(
            float, (fit.period[k], fit.transit_time[k], fit.duration[k])
        )
        phase = ((x - epoch) / p + 0.5) % 1 - 0.5
        primary = abs(phase) < width / (2 * p)
        other = abs(phase) > 0.5 - width / (2 * p)
        if min(primary.sum(), other.sum()) < 3 or not np.isfinite(fit.power[k]):
            continue

        def depth(mask, baseline=~(primary | other)):
            return [
                round(float((np.median(f[baseline]) - np.median(f[mask])) * 1e6))
                for f in (flux, wide)
            ]

        results.append(
            dict(
                factor=factor,
                period=round(p, 6),
                primary_ppm=depth(primary),
                secondary_ppm=depth(other),
            )
        )
    return dict(
        status="Exploratory period refit",
        bins=len(x),
        fits=results,
        sinusoid_days=round(float(1 / freq[power.argmax()]), 6),
    )


def vsx(data, lead):
    lines = data.decode("utf-8-sig").splitlines()
    if not any(line.startswith("#Name: B/vsx") for line in lines) or any(
        "error" in line.lower() for line in lines if line.startswith("#INFO")
    ):
        raise ValueError("Unverified VSX response")
    content = [line for line in lines if line.strip() and not line.startswith("#")]
    if not content:
        return []
    if len(content) < 3 or content[0].split("\t") != [
        "Name",
        "Type",
        "Period",
        "Epoch",
        "RAJ2000",
        "DEJ2000",
    ]:
        raise ValueError("Unexpected VSX schema")
    rows = []
    for r in csv.DictReader([content[0], *content[3:]], delimiter="\t"):
        dx = ((float(r["RAJ2000"]) - lead["ra"] + 180) % 360 - 180) * math.cos(
            math.radians(lead["dec"])
        )
        sep = 3600 * math.hypot(dx, float(r["DEJ2000"]) - lead["dec"])
        rows.append(
            dict(
                name=r["Name"].strip(),
                kind=r["Type"].strip(),
                period=r["Period"].strip(),
                separation_arcsec=round(sep, 2),
            )
        )
    return sorted(rows, key=lambda r: r["separation_arcsec"])
