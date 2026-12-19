"""Localize two clocks in a crowded TESS field with independent Gaia geometry."""

import argparse
import json
from pathlib import Path
import sys
from urllib.request import urlopen

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "forward")]
import detector as d
import transits as tr
from spoc import require

CAT = tr.load(HERE / "field.json")
(PLANET,) = [
    r
    for r in tr.load(HERE.parent / "forward/roster.json")["targets"]
    if r["tic"] == 267572272
]
TARGET = "2133946843094378752"
BINARY = CAT["eb"]["source_id"]
# Convert inverse TCB days to inverse TDB days. The phase is fitted anew.
FREQ = float(CAT["eb"]["frequency"]) / (1 - 1.550519768e-8)
TRAIN = (26, 40)
HOLD = (74, 80)
LIMIT = 70_000_000


def get(folder, s, download):
    (name,) = [r["name"] for r in CAT["visits"] if r["sector"] == s]
    path = folder / name
    if download and not path.exists():
        folder.mkdir(exist_ok=True, parents=True)
        url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04d}/0000/0002/6757/2272/{name}"
        with urlopen(url, timeout=90) as conn:
            raw = conn.read(LIMIT + 1)
            require(
                len(raw) == int(conn.headers["Content-Length"]) <= LIMIT
                and raw.startswith(b"SIMPLE  ="),
                "invalid product",
            )
        with path.open("xb") as f:
            f.write(raw)
    return path


def sky(t, wcs):
    years = (np.median(t) + 2457000.0 - 2451545.0) / 365.25 + 2000.0 - 2016.0
    stars = {}
    for r in CAT["stars"]:
        dec = r["dec"]
        x = r["ra"] + years * (r["pmra"] or 0) / 3.6e6 / np.cos(np.deg2rad(dec))
        y = dec + years * (r["pmdec"] or 0) / 3.6e6
        stars[r["id"]] = np.asarray(wcs.world_to_pixel_values(x, y))
    return stars


def read(path, s):
    raw = path.read_bytes()
    with fits.open(path, memmap=False) as hdus:
        head = hdus[0].header
        ext = hdus[1].header
        require(
            head["TICID"] == ext["TICID"] == PLANET["tic"]
            and head["SECTOR"] == s
            and head["TELESCOP"] == "TESS"
            and ext["TIMESYS"] == "TDB"
            and ext["TIMEREF"] == "SOLARSYSTEM"
            and ext["TIMEUNIT"] == "d"
            and ext["BJDREFI"] == 2457000
            and ext["BJDREFF"] == ext.get("TIMEZERO", 0) == 0
            and abs(ext["TIMEDEL"] * 86400 - 120) < 1e-4,
            "product identity",
        )
        end = 0
        for hdu in hdus:
            layout = hdu.fileinfo()
            require(layout["hdrLoc"] == end, "layout")
            start = end
            end = layout["datLoc"] + layout["datSpan"]
            if (
                hdu.name == "TARGET COSMIC RAY"
                and layout["datSpan"] == 0
                and "CHECKSUM" not in hdu.header
            ):
                continue
            require("CHECKSUM" in hdu.header, "missing checksum")
            total = int(np.frombuffer(raw[start:end], dtype=">u4").sum(dtype=np.uint64))
            while total > 0xFFFFFFFF:
                total = (total & 0xFFFFFFFF) + (total >> 32)
            require(total == 0xFFFFFFFF, "HDU checksum")
        require(end == len(raw), "file length")
        data = hdus[1].data
        time = data["TIME"].astype(float)
        offsets = np.stack([data["POS_CORR1"], data["POS_CORR2"]], axis=1).astype(float)
        y = data["FLUX"].astype(float)
        err = data["FLUX_ERR"].astype(float)
        mask = (data["QUALITY"] == 0) & np.isfinite(time) & np.isfinite(offsets).all(1)
        mask &= np.isfinite(y + err).all((1, 2)) & (err > 0).all((1, 2))
        t = time[mask]
        require(len(t) > 6000 and np.all(np.diff(t) > 0), "insufficient data")
        coords = sky(t, WCS(hdus[2].header))
        aperture = (hdus[2].data.ravel() & 2) != 0
    return t, y[mask], err[mask], offsets[mask], coords, aperture


def locate(pixels, signal, noise, stars):
    """Position from the difference image alone, then compare to Gaia."""
    # Fit an integrated core and a constant without giving it a candidate position.
    uncertainty = noise / np.median(noise)

    def residual(a):
        x, y, w, h, flux, bg = a
        return (
            d.response(pixels, [x, y], (w, h))[:, 0] * flux + bg - signal
        ) / uncertainty

    start = pixels[np.argmax(signal / uncertainty)]
    limit = pixels.max(axis=0)
    fit = least_squares(
        residual,
        [*start, 0.74, 0.74, max(signal.max() * 4, 1e-6), 0],
        x_scale="jac",
        bounds=(
            [-1, -1, 0.35, 0.35, 0, -np.inf],
            [*(limit + 1), 1.6, 1.6, np.inf, np.inf],
        ),
    )
    require(fit.success, "location fit")
    center = fit.x[:2]
    distances = {k: float(np.linalg.norm(center - xy)) for k, xy in stars.items()}
    return dict(
        center=center.tolist(),
        widths=fit.x[2:4].tolist(),
        closest=min(distances, key=distances.get),
        target=distances[TARGET],
        binary=distances[BINARY],
    )


def sector(path, s):
    t, cube, error, motion, stars, aperture = read(path, s)
    ny, nx = cube.shape[1:]
    pixels = np.indices((ny, nx))[::-1].reshape(2, -1).T
    y = cube.reshape(len(t), -1)
    y -= np.mean(y, axis=0)
    noise = np.median(error.reshape(len(t), -1), axis=0)
    # Pixel coordinates refer to the fiducial pointing.
    stars = {k: v + np.median(motion, axis=0) for k, v in stars.items()}
    target = stars[TARGET]
    ids = [TARGET] + [
        r["id"]
        for r in CAT["stars"]
        if r["id"] != TARGET
        and np.linalg.norm(stars[r["id"]] - target) < 3.2
        and r["phot_g_mean_mag"] < 15.5
    ]
    require(BINARY in ids, "binary off stamp")
    weights, _ = d.spatial(pixels, np.array([stars[k] for k in ids]), noise)
    design = d.time_design(t, motion)
    nuisance = d.basis(design)
    clean = d.remove(y, nuisance)
    # Fix the observed binary harmonic from Gaia, allow an arbitrary phase.
    pair = d.remove(d.harmonics(t, 2 * FREQ, 1), nuisance)
    amplitudes = np.linalg.lstsq(pair, clean, rcond=None)[0]
    axis = np.linalg.svd(amplitudes / noise, full_matrices=False)[0][:, 0]
    image = axis @ amplitudes
    if abs(image.min()) > image.max():
        image = -image
    info = locate(pixels, image, noise, stars)
    projection = d.basis(np.column_stack((design, d.harmonics(t, FREQ))))
    residual = d.remove(y, projection)
    nearest = np.argmin(np.linalg.norm(pixels - target, axis=1))

    def curve(x, w):
        sigma = np.linalg.norm(w * noise)
        return t, (x @ w) / sigma, np.ones(len(t))

    channels = dict(
        raw=curve(clean, aperture),
        temporal=curve(residual, aperture),
        spatial=curve(residual, weights[0]),
        core=curve(residual, (np.arange(len(noise)) == nearest)),
        wings=curve(residual, aperture & (np.arange(len(noise)) != nearest)),
    )
    report = dict(
        sector=s,
        sha256=tr.digest(path),
        cadences=len(t),
        binary=info,
        shape=[ny, nx],
        target_xy=target.tolist(),
        binary_xy=stars[BINARY].tolist(),
        components=ids,
        aperture_pixels=int(aperture.sum()),
    )
    return report, channels, (pixels, stars, noise, projection, residual, image)


def evaluate(report, channels, assets, line):
    pixels, stars, noise, q, residual, image = assets
    t = channels["spatial"][0]
    delta = (t - line["epoch"] + line["period"] / 2) % line["period"] - line[
        "period"
    ] / 2
    profile = tr.native.shape(delta * tr.DAY, PLANET["hours"] * 60, 0.2)
    h = -d.remove(profile, q)
    decrease = h @ residual / (h @ h)
    report["dimming"] = locate(pixels, decrease, noise, stars)
    report["maps"] = dict(
        harmonic=image.round(6).tolist(), dimming=decrease.round(6).tolist()
    )
    timing = {}
    for name, visit in channels.items():
        points = tr.measurements(visit, PLANET)
        errors = [
            tr.distance(line, center, line["epoch"], PLANET["period"])[1]
            for center, _ in points
        ]
        timing[name] = dict(
            events=len(points),
            median_minutes=float(np.median(np.abs(errors))) if points else None,
            errors=errors,
        )
    report["timing"] = timing

    def near(fit, k, which):
        return fit["closest"] == k and fit[which] < 0.5

    def consistent(name):
        r = timing[name]
        return r["events"] >= 3 and r["median_minutes"] <= 10

    report["checks"] = dict(
        binary=near(report["binary"], BINARY, "binary"),
        dimming=near(report["dimming"], TARGET, "target"),
        spatial=consistent("spatial"),
        core=consistent("core"),
        wings=consistent("wings"),
    )
    return report


def run(folder, mode, download):
    field = tr.digest(HERE / "field.json")
    if mode == "forecast":
        measured = [sector(get(folder, s, download), s) for s in TRAIN]
        line = tr.linear_fit(*(v[1]["spatial"] for v in measured), PLANET)
        require(line is not None, "no clock")
        return dict(
            field=field, clock=line, training=[evaluate(*v, line) for v in measured]
        )
    pred = HERE / "hat-clock.json"
    require(
        tr.digest(pred) + " hat-clock"
        in (HERE / "seals.sha256").read_text().splitlines(),
        "unsealed prediction",
    )
    early = tr.load(pred)
    require(early["field"] == field, "changed catalogue")
    reports = [
        evaluate(*sector(get(folder, s, download), s), early["clock"]) for s in HOLD
    ]
    return dict(
        star=PLANET["planet"],
        forecast=tr.digest(pred),
        visits=reports,
        consistent=all(all(r["checks"].values()) for r in reports),
        promoted=False,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["forecast", "check"])
    p.add_argument("folder", type=Path)
    p.add_argument("--download", action="store_true")
    args = p.parse_args()
    print(
        json.dumps(
            run(args.folder, args.mode, args.download),
            sort_keys=True,
            indent=2,
            allow_nan=False,
        )
    )
