"""Offline remeasurement of follow-up to anonymous rows in ../extended.

Read only original custody files. Write anonymous, rounded measurements to stdout.
"""

import argparse
import csv
import hashlib
import io
import json
import sys
import zipfile
import zlib
from pathlib import Path

import numpy as np
from astropy import constants as const
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "station"), str(ROOT / "engine")]
import science
import transit

iers.conf.auto_download = False
BKJD = 2454833.0
SAMPLE = "6fb13b5dd8b90385fdc681eca8c222044297095708a51bdde8db440aa37d2c97"


def require(test, reason):
    if not test:
        raise ValueError(reason)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def encoded(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False).encode()


def load(path):
    raw = path.read_bytes()
    record = json.loads(path.with_suffix(path.suffix + ".meta").read_bytes())
    require(digest(raw) == record["sha256"], "archive checksum")
    return raw.decode().splitlines()


def table(path):
    return list(csv.DictReader(line for line in load(path) if not line.startswith("#")))


def unique(rows, key, value):
    found = [r for r in rows if str(r[key]) == str(value)]
    require(len(found) == 1, "ambiguous identity")
    return found[0]


def sep(r, pos):
    return float(
        SkyCoord(float(r["ra"]), float(r["dec"]), unit="deg").separation(pos).arcsec
    )


def geometry(folder, header, cross_id, fit, field):
    sid = header["GAIAID"].split()[-1]
    pos = SkyCoord(header["RA_OBJ"], header["DEC_OBJ"], unit="deg")
    g = unique(field, "source_id", sid)
    shifted = SkyCoord(
        float(g["ra"]), float(g["dec"]), unit="deg"
    ).spherical_offsets_by(
        (2011.3558 - 2016.0) * float(g["pmra"]) * u.mas,
        (2011.3558 - 2016.0) * float(g["pmdec"]) * u.mas,
    )
    counterpart = unique(table(folder / "dr4.csv"), "source_id", cross_id)
    require(
        shifted.separation(pos).arcsec < 0.1 and sep(counterpart, pos) < 0.1,
        "cross-release position",
    )
    require(sum(sep(r, pos) < 1 for r in field) == 1, "DR3 ambiguity")
    require(
        abs(float(g["phot_g_mean_mag"]) - float(counterpart["phot_g_mean_mag"])) < 0.1,
        "magnitude mismatch",
    )
    dr3 = unique(table(folder / "ap3.csv"), "source_id", sid)
    dr4 = unique(table(folder / "ap.csv"), "source_id", cross_id)
    cat = [
        r
        for r in table(folder / "stellar.csv")
        if r["st_delivname"] == "q1_q17_dr25_stellar"
    ]
    kepler = unique(cat, "kepid", header["KEPLERID"])
    radii = [
        float(kepler["radius"]),
        float(dr3["radius_gspphot"]),
        float(dr4["radius_gspphot"]),
    ]
    depth = fit["depth_ppm"] * 1e-6
    size = min(radii) * const.R_sun / const.R_jup * np.sqrt(depth)
    mass = float(dr4["mass_gspphot"]) * const.M_sun
    period = fit["period"] * u.day
    axis = (const.G * mass * (period / (2 * np.pi)) ** 2) ** (1 / 3)
    ratio = (radii[-1] * const.R_sun / axis).to_value(u.one)
    duration = period.to_value(u.h) * np.arcsin(ratio * (1 + np.sqrt(depth))) / np.pi
    return {
        "duration_test": stellar_chord(
            radii,
            [
                float(kepler["mass"]),
                float(dr3["mass_flame"]),
                float(dr4["mass_gspphot"]),
                float(dr4["mass_flame"]),
            ],
            fit["period"],
            fit["hours"],
            depth,
        ),
        "stellar_radii_solar": [round(x, 2) for x in radii],
        "smallest_uniform_rj": round(float(size), 2),
        "double_brightness_rj": round(float(size / np.sqrt(2)), 2),
        "central_duration_hours": round(float(duration), 1),
        "search_width_hours": round(fit["hours"], 1),
        "ruwe_dr3": round(float(g["ruwe"]), 2),
        "changed_id": sid != cross_id,
        "delta_g_le_one_within_21_arcsec": sum(
            r is not g
            and sep(r, pos) < 21
            and float(r["phot_g_mean_mag"]) <= float(g["phot_g_mean_mag"]) + 1
            for r in field
        ),
    }


def clocks(series, ref, events):
    """Repeat the Kepler fit without each observed dip, never use follow-up depths."""
    cov = {}
    best = science.timefit(series, ref, uncertainty=cov)
    require(best and best["fit"] and cov, "Kepler fit unavailable")
    alternate = [ref]
    for event in events:
        left = abs(series[0] - event["bkjd"]) > 2 * ref["hours"] / 24
        fit = science.timefit(series[:, left], ref)
        require(fit and fit["fit"], "omission fit unsupported")
        alternate.append(fit)
    return best, cov, alternate


def near(t, fit):
    p, e = fit["period"], fit["epoch"]
    return e + p * np.rint((t - e) / p)


def sparse(t, f, group, fit, others):
    """Visits can be clustered. Count distinct predicted cycles separately."""
    t = np.array(t) - BKJD
    f = np.array(f, dtype=float)
    require(np.isfinite(t + f).all() and min(f) > 0, "bad photometry")
    group = np.array(group)
    for g in np.unique(group):
        use = group == g
        f[use] /= np.median(f[use])
    masks = [abs(t - near(t, clock)) <= fit["hours"] / 48 for clock in [fit] + others]
    events = np.unique(near(t[masks[0]], fit))
    depths = [1 - np.median(f[masks[0] & (near(t, fit) == e)]) for e in events]
    return {
        "points": len(t),
        "in_window": int(masks[0].sum()),
        "any_clock": int(np.logical_or.reduce(masks).sum()),
        "all_clocks": int(np.logical_and.reduce(masks).sum()),
        "cycles": len(events),
        "scatter_ppm": round(float(science.mad(f) * 1e6)),
        "cycle_median_depth_ppm": round(float(np.median(depths) * 1e6))
        if depths
        else None,
    }


def surveys(folder, n, pos, fit, others):
    def read(kind):
        return json.loads("\n".join(load(folder / f"{n}.{kind}.json")))

    cone = read("cone")
    gaia = read("gaia")
    star = unique(cone["rows"], "star_id", gaia["star_id"])
    require(
        sep(star, pos) < 0.1
        and gaia["time_scale"] == "tdb"
        and gaia["gaia_release"] == "dr4",
        "Gaia association",
    )
    g = gaia["columns"]
    ok = np.array(g["q_g"]) == 0
    require(
        len(set(np.array(g["transit_id"])[ok])) == ok.sum(), "repeated Gaia transits"
    )
    result = {
        "gaia": sparse(
            np.array(g["bjd_tdb_g"])[ok],
            np.array(g["g_flux"])[ok],
            np.zeros(ok.sum()),
            fit,
            others,
        )
    }
    lines = load(folder / f"{n}.asas.csv")
    target = next(json.loads(s[10:]) for s in lines if s.startswith("# object: "))
    require(
        target["star_id"] == star["star_id"] and "# time: bjd TDB, jd UTC" in lines,
        "ASAS-SN record",
    )
    asas = [
        r
        for r in csv.DictReader(s for s in lines if not s.startswith("#"))
        if int(r["quality"]) == 0 and int(r["detected"]) and float(r["flux"]) > 0
    ]
    result["asassn"] = sparse(
        [float(r["bjd"]) for r in asas],
        [float(r["flux"]) for r in asas],
        [r["field"] + r["camera"] + r["band"] for r in asas],
        fit,
        others,
    )
    zpath = folder / f"{n}.ztf.csv"
    require(zpath.is_file(), "missing ZTF photometry")
    zrows = [r for r in table(zpath) if int(r["catflags"]) == 0]
    coords = SkyCoord(
        [float(r["ra"]) for r in zrows], [float(r["dec"]) for r in zrows], unit="deg"
    )
    z = [r for r, d in zip(zrows, coords.separation(pos).arcsec, strict=True) if d < 1]
    when = Time(
        [float(r["mjd"]) for r in z],
        format="mjd",
        scale="utc",
        location=EarthLocation.from_geodetic(-116.86, 33.36, 1700),
    )
    bjd = (when.tdb + when.light_travel_time(pos)).jd
    result["ztf"] = sparse(
        bjd,
        [10 ** (-0.4 * float(r["mag"])) for r in z],
        [r["oid"] for r in z],
        fit,
        others,
    )
    require(
        len({(r["camera"], r["image_num"]) for r in asas}) == len(asas)
        and len({r["expid"] for r in z}) == len(z),
        "repeated exposures",
    )
    return result, gaia["source_id"]


def lens_ceiling(span):
    """Upper depth in ppm given a maximum half chord and brightness <= 2 × mean."""
    if span >= 1:
        return None
    bulge = span**2 / (1 + np.sqrt(1 - span**2))
    area = 4 * np.sqrt(2) / 3 * 9 / (16 * np.sqrt(3)) * bulge**1.5
    return round(float(min(1.0, 2 * area / np.pi) * 1e6), 2)


def stellar_chord(radii, mass, period, width, depth):
    """Stress the most compact star, largest listed mass, and widest plausible chord."""
    axis = (
        const.G * max(mass) * const.M_sun * (period * u.day / (2 * np.pi)) ** 2
    ) ** (1 / 3)
    scale = (axis / (min(radii) * const.R_sun)).to_value(u.one)
    # Invert the cap at the fitted depth for a lower limit on first-to-last contact.
    bulge = (depth * np.pi * 2 / np.sqrt(6)) ** (2 / 3)
    duration = period * 24 * np.arcsin(np.sqrt(2 * bulge - bulge**2) / scale) / np.pi
    return {
        "max_mass_solar": round(max(mass), 4),
        "span_at_width": round(float(scale * np.sin(np.pi * width / (period * 24))), 8),
        "minimum_contact_hours": round(float(duration), 2),
        "max_depth_ppm_if_search_width_is_contact": lens_ceiling(
            scale * np.sin(np.pi * width / (period * 24))
        ),
        "max_depth_ppm_at_template_support": lens_ceiling(
            scale * np.sin(np.pi * 1.2 * width / (period * 24))
        ),
        "max_depth_ppm_if_twice_search_width": lens_ceiling(
            scale * np.sin(np.pi * 2 * width / (period * 24))
        ),
    }


def sectors(folder, visit, pos):
    got = {int(k[3:]) for k in visit["inputs"] if k.startswith("cut")}
    require(got == set(visit["available"]), "sector coverage changed")
    for label, spec in sorted(visit["inputs"].items()):
        if not label.startswith("cut"):
            continue
        sid = int(label[3:])
        blob = zlib.decompress((folder / "packed-tess" / spec["sha256"]).read_bytes())
        require(
            digest(blob) == spec["sha256"] and len(blob) == spec["bytes"], "cutout hash"
        )
        with zipfile.ZipFile(io.BytesIO(blob)) as archive:
            (name,) = [n for n in archive.namelist() if n.endswith(".fits")]
            with fits.open(io.BytesIO(archive.read(name))) as h:
                head = h[1].header
                require(
                    h[0].header["SECTOR"] == sid
                    and head["TIMESYS"] == "TDB"
                    and head["TIMEREF"] == "SOLARSYSTEM"
                    and head["TIMEPIXR"] == 0.5,
                    "sector time reference",
                )
                require(h[1].columns["FLUX"].unit == "e-/s", "TESS flux unit")
                data = h[1].data
                good = (data["QUALITY"] == 0) & np.isfinite(data["TIME"])
                times = data["TIME"][good] + head["BJDREFI"] + head["BJDREFF"] - BKJD
                wcs = WCS(h[2].header)
                x, y = wcs.world_to_pixel(pos)
                require(
                    max(abs(float(x) - 4), abs(float(y) - 4)) < 1, "wrong TESS field"
                )
                yield times, data["FLUX"][good].astype(float), wcs, head["TIMEDEL"]


def predicted_flux(folder, n, pos):
    # A faint star in a crowded field can sit below the median outer background.
    # Use the catalogued T magnitude to put differential counts on a target scale.
    lines = [
        s for s in load(folder / f"{n}.tic.tsv") if s.strip() and not s.startswith("#")
    ]
    matches = []
    for row in csv.DictReader([lines[0], *lines[3:]], delimiter="\t"):
        if sep({"ra": row["RAJ2000"], "dec": row["DEJ2000"]}, pos) < 1:
            matches.append(row)
    require(len(matches) == 1, "TIC ambiguity")
    return 10 ** (0.4 * (20.44 - float(matches[0]["Tmag"])))


def aperture(times, cube, wcs, star, flux0):
    year = 2000 + (np.median(times) + BKJD - 2451545.0) / 365.25
    dt = (year - 2016) / 3600000.0
    ra, dec = float(star["ra"]), float(star["dec"])
    x, y = wcs.world_to_pixel_values(
        ra + dt * float(star["pmra"]) / np.cos(np.radians(dec)),
        dec + dt * float(star["pmdec"]),
    )
    yy, xx = np.indices(cube.shape[1:])
    radius = np.hypot(xx - x, yy - y)
    choose = radius <= 1.5
    average = np.nanmedian(cube, axis=0)
    outer = (radius > 3) & (average <= np.nanmedian(average[radius > 3]))
    valid = np.isfinite(cube[:, choose | outer]).all(axis=1)
    require(
        choose.sum() >= 4 and outer.sum() >= 10 and valid.sum() > 50, "bad aperture"
    )
    weights = choose.astype(float) - outer * (choose.sum() / outer.sum())
    selected = cube[valid]
    total = np.median(selected[:, choose].sum(axis=1))
    require(total > 0, "nonpositive raw count scale")
    diff = selected[:, choose | outer] @ weights[choose | outer]

    # The aperture operator is fixed. Injected flux losses pass through it linearly.
    throughput = []
    fraction = []
    for sigma in [0.6, 0.9]:

        def response(offset, scale=sigma):
            return ndtr((offset + 0.5) / scale) - ndtr((offset - 0.5) / scale)

        psf = response(xx - x) * response(yy - y)
        throughput.append(float(np.sum(weights * psf)))
        fraction.append(float(psf[choose].sum() * flux0 / total))
    return times[valid], -diff * 1e6 / flux0, throughput, fraction


def response_depth(t, y, center, width, cadence, inject=None):
    """Partial out a local line, keeping exposure integration explicit."""
    dt = t - center
    inside = abs(dt) <= 1.6 * width
    dt = dt[inside]
    expected = width / cadence
    if (
        sum(abs(dt) <= 0.5 * width) < 0.7 * expected
        or min(sum(dt < -0.75 * width), sum(dt > 0.75 * width)) < 0.6 * expected
    ):
        return None
    offsets = cadence * np.arange(-4, 5) / 9
    template = science.box(dt[:, None] + offsets, width).mean(axis=1)
    X = np.column_stack([np.ones_like(dt), dt / width])
    projected = template - X @ np.linalg.lstsq(X, template, rcond=None)[0]
    weights = projected / (projected @ projected)
    if inject is not None:
        # Measure a unit dip on each alternative clock with the nominal filter.
        # This conditional response can be negative when the dip hits a shoulder.
        return [
            round(
                float(
                    weights
                    @ science.box(
                        (dt + (center - value))[:, None] + offsets, width
                    ).mean(axis=1)
                ),
                3,
            )
            for value in inject
        ]
    return float(weights @ y[inside])


def event_checks(folder, visit, pos, sid, field, fit, cov, others, flux0):
    width = fit["hours"] / 24
    out = []
    cadence_count = 0
    for times, cube, wcs, exposure in sectors(folder, visit, pos):
        cadence_count += len(times)
        t0 = near(np.median(times), fit)
        j = round((t0 - fit["epoch"]) / fit["period"])
        sigma = np.sqrt(
            cov["epoch_var"] + 2 * j * cov["cross"] + j**2 * cov["period_var"]
        )
        grid = [t0, *[near(t0, x) for x in others], t0 - 2 * sigma, t0 + 2 * sigma]
        # Every sector is shorter than half a period. Keep boundary cases and gaps.
        if max(grid) + width / 2 < times.min() or min(grid) - width / 2 > times.max():
            continue
        t, y, gains, fractions = aperture(
            times, cube, wcs, unique(field, "source_id", sid), flux0
        )
        values = [response_depth(t, y, g, width, exposure) for g in grid]
        controls = []
        for trial in np.linspace(t.min() + 1.6 * width, t.max() - 1.6 * width, 300):
            if min(abs(trial - g) for g in grid) < 2.5 * width:
                continue
            contrast = response_depth(t, y, trial, width, exposure)
            if contrast is not None:
                controls.append(contrast)
        require(len(controls) > 50, "too few control windows")
        null = np.array(controls)
        threshold = np.quantile(null, 0.975)
        baseline = np.median(null)

        shifted = [null + fit["depth_ppm"] * g for g in [min(gains), max(gains), 1]]

        out.append(
            {
                "sigma_hours": round(float(sigma * 24), 2),
                "original_shift_hours": round(float((grid[1] - t0) * 24), 2),
                "omit_shift_hours": round(
                    float(max(abs(g - t0) for g in grid[2:-2]) * 24), 2
                ),
                "aperture_share": [
                    round(f, 3) for f in [min(fractions), max(fractions)]
                ],
                "throughput": [round(g, 3) for g in gains],
                "control_windows": len(controls),
                "control_median_ppm": round(float(baseline)),
                "control_975_ppm": round(float(threshold)),
                "depth_ppm": [round(x) if x is not None else None for x in values],
                "clock_response": response_depth(t, y, t0, width, exposure, grid),
                "recovered_fraction": [
                    round(float(np.mean(x > threshold)), 3) for x in shifted
                ],
                "core_points": int(sum(abs(t - t0) <= 0.5 * width)),
                "expected_core": round(width / exposure),
            }
        )
    return {
        "sectors": len(visit["available"]),
        "cadences": cadence_count,
        "opportunities": out,
    }


def run(folder):
    archive = folder / "kepler"
    sample = (archive / "sample.json").read_bytes()
    require(digest(sample) == SAMPLE, "sample mismatch")
    rows = sorted(json.loads(sample), key=lambda x: x["sha256"])
    visits = []
    for p in sorted((folder / "station/watch").glob("*.json")):
        v = json.loads(p.read_bytes())
        require(digest(encoded(v)) == p.stem, "watch report changed")
        visits.append(v)
    require(len(visits) == 3, "wrong watch set")
    reports = {}
    for n in (7, 13, 16):
        row = rows[n - 1]
        (visit,) = [v for v in visits if int(v["info"]["kic"]) == row["kic"]]
        reference = visit["info"]["reference"]
        require(
            all(reference[k] == row["ext"][k] for k in ("period", "epoch", "hours")),
            "wrong forecast",
        )
        prior = (archive / (row["ident"] + ".fits")).read_bytes()
        require(digest(prior) == row["sha256"], "wrong Kepler exposure")
        with fits.open(io.BytesIO(prior)) as hdus:
            header = hdus[0].header
            require(int(header["KEPLERID"]) == row["kic"], "source mismatched")
            series = transit.series(hdus[1].data, "observed")
        fit, cov, others = clocks(series, reference, row["ext"]["events"])
        for k in ("period", "epoch", "depth_ppm"):
            require(
                abs(fit[k] - visit["result"]["fit"][k]) < 1e-6, "Kepler fit changed"
            )
        field = table(folder / f"{n}.field.csv")
        pos = SkyCoord(header["RA_OBJ"], header["DEC_OBJ"], unit="deg")
        data, cross_id = surveys(folder, n, pos, fit, others)
        sid = header["GAIAID"].split()[-1]
        reports[str(n)] = {
            "kepler_depth_ppm": round(fit["depth_ppm"]),
            "star": geometry(folder, header, cross_id, fit, field),
            "sparse": data,
            "tess": event_checks(
                folder,
                visit,
                pos,
                sid,
                field,
                fit,
                cov,
                others,
                predicted_flux(folder, n, pos),
            ),
        }
    for fname in ("eb.csv", "nss.csv"):
        lines = load(folder / fname)
        require(
            lines[0].startswith("source_id,") and not table(folder / fname),
            "check binary matches",
        )
    receipts = {
        str(p.relative_to(folder)): digest(p.read_bytes())
        for p in sorted(folder.rglob("*"))
        if p.is_file() and p.suffix != ".meta"
    }
    metadata = {p.name: digest(p.read_bytes()) for p in folder.glob("*.meta")}
    return {
        "metadata": digest(encoded(metadata)),
        "archive": digest(encoded(receipts)),
        "inputs": len(receipts),
        "rows": reports,
    }


def recount(doc):
    """Check the public duration calculation and summarize event coverage."""
    result = {}
    for n, row in doc["rows"].items():
        test = row["star"]["duration_test"]
        ceiling = lens_ceiling(test["span_at_width"])
        require(
            ceiling == test["max_depth_ppm_if_search_width_is_contact"],
            "duration mismatch",
        )
        windows = row["tess"]["opportunities"]
        supported = [event for event in windows if event["depth_ppm"][0] is not None]
        result[n] = {
            "sparse_samples": sum(x["points"] for x in row["sparse"].values()),
            "sparse_in_nominal_window": sum(
                x["in_window"] for x in row["sparse"].values()
            ),
            "nominal_sparse_white_noise_snr": round(
                row["kepler_depth_ppm"]
                * sum(
                    x["in_window"] / x["scatter_ppm"] ** 2
                    for x in row["sparse"].values()
                )
                ** 0.5,
                2,
            ),
            "tess_windows": len(windows),
            "tess_measurable": len(supported),
            "above_control_cut": sum(
                x["depth_ppm"][0] > x["control_975_ppm"] for x in supported
            ),
            "duration_ceiling_ppm": ceiling,
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path, nargs="?")
    folder = parser.parse_args().directory
    if folder is None:
        output = recount(
            json.loads(Path(__file__).with_name("measurements.json").read_bytes())
        )
    else:
        output = run(folder)
    print(json.dumps(output, indent=2, sort_keys=True, allow_nan=False))
