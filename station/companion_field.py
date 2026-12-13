"""Independent TESS field photometry and correlated Gaia diagnostics for velocity matches."""

import io
import json
from zipfile import ZipFile

import numpy as np
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from scipy.stats import chi2
from scipy.ndimage import median_filter

import anomalies
import companion_review as orbits
import gaia_epochs
import lab_review

CUT = "https://mast.stsci.edu/tesscut/api/v0.1/"


def context(lab, refs, star):
    sid = star["source_id"]

    def query(table, cols):
        rows = lab.tap(
            refs,
            lab.GAIA,
            f"SELECT TOP 10 source_id,{cols} FROM gaiadr4.{table} WHERE source_id={int(sid)}",
            "source_id " + cols.replace(",", " "),
        )
        if len(rows) >= 10 or any(v["source_id"] != sid for v in rows):
            raise ValueError("Ambiguous Gaia solutions")
        return rows

    mass = query(
        "nss_masses",
        "combination_method,m1,m1_ref,m2,flag,fluxratio_lower,fluxratio_upper",
    )
    if len(mass) != 1:
        raise ValueError("Unresolved mass provenance")
    xp = query(
        "ap_xp",
        "teff_gspphot,logg_gspphot,radius_gspphot,mass_gspphot,ag_gspphot,mass_flame,flags_flame",
    )
    nss = query(
        "nss_two_body_orbit",
        "solution_type,period,period_error,eccentricity,gof,semi_amplitude_primary",
    )
    lia = query(
        "rvs_two_body_orbit",
        "period,period_error,semi_amplitude_primary,rv_nb_combined_transits,rv_nb_deblended_transits",
    )
    field = lab.tap(
        refs,
        lab.GAIA,
        "SELECT TOP 100 source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE "
        + lab.cone(star, 60 / 3600)
        + " AND phot_g_mean_mag IS NOT NULL ORDER BY phot_g_mean_mag",
        "source_id ra dec phot_g_mean_mag",
    )
    mag = anomalies.number(star, "phot_g_mean_mag")
    neighbors = [
        v
        for v in field
        if v["source_id"] != sid and anomalies.number(v, "phot_g_mean_mag") <= mag + 5
    ]
    center = SkyCoord(float(star["ra"]), float(star["dec"]), unit="deg")
    for v in neighbors:
        pos = SkyCoord(float(v["ra"]), float(v["dec"]), unit="deg")
        v.update(
            arcsec=round(float(center.separation(pos).arcsec), 2),
            delta_g=round(float(v["phot_g_mean_mag"]) - mag, 2),
        )
    return dict(
        mass=mass[0],
        xp=xp,
        solutions=nss,
        lia=lia,
        neighbors=neighbors,
        field_capped=len(field) == 100,
    )


def velocity(e, unit, rows):
    """With the orbital shape fixed, stress the scale and remove each velocity once."""
    best = e["solution"]["models"][0]
    bias = float(e["row"]["tentative_parallax_bias"])
    if orbits.velocity_check(rows, unit, best, bias) != e["deep"]["velocity"]:
        raise ValueError("Velocity evidence changed")
    good = [v for v in rows if v["rv_validity_flag"] and v["rv_assumed_sb2"] is False]
    t, y, err = np.array(
        [
            [v[k] for k in ("obs_time_rv", "radial_velocity", "radial_velocity_error")]
            for v in good
        ]
    ).T
    x = orbits.orbital_velocity(unit, best, bias, t - 2739.375)

    def fit(keep):
        w = 1 / err[keep] ** 2
        obs = y[keep] - np.average(y[keep], weights=w)
        model = x[keep] - np.average(x[keep], weights=w)
        scale = (w @ (obs * model)) / (w @ model**2)
        z = (obs - np.sign(scale) * model) / err[keep]
        return (
            float(scale),
            float(w @ obs**2 - z @ z),
            float(z @ z),
            float(np.max(abs(z))),
        )

    ix = np.arange(len(x))
    scale, _, chi, z = fit(ix)
    drops = [fit(ix != j) for j in ix]
    m = best["axis_mas"] / (best["parallax_mas"] - bias)
    factor = m**3 / (best["days"] / 365.25) ** 2
    return dict(
        amplitude=round(abs(scale), 3),
        range=[round(float(f(np.abs([v[0] for v in drops]))), 3) for f in (min, max)],
        worst_delta=round(min(v[1] for v in drops), 2),
        max_residual=round(z, 2),
        reduced_chi=round(chi / (len(y) - 1), 2),
        nominal_p=float(chi2.sf(chi, len(y) - 1)),
        primary_for_two=round(float(np.sqrt(8 / factor) - 2), 3),
    )


def aperture(raw, star, sector, camera, ccd):
    """Extract two sky-subtracted apertures. Use a 30-minute time grid in every sector."""
    with ZipFile(io.BytesIO(raw)) as z:
        files = [v for v in z.infolist() if v.filename.lower().endswith(".fits")]
        if not 1 <= len(files) <= 16 or sum(v.file_size for v in files) > 128 * 1024**2:
            raise ValueError("Unexpected companion cutout archive")
        match = []
        for f in files:
            with z.open(f) as stream:
                h = fits.Header.fromfile(stream)
            if (h.get("SECTOR"), h.get("CAMERA"), h.get("CCD")) == (
                sector,
                camera,
                ccd,
            ):
                match.append(f)
        if len(match) != 1:
            raise ValueError("Ambiguous companion detector")
        with fits.open(io.BytesIO(z.read(match[0]))) as h:
            x, y = map(
                float,
                WCS(h[2].header).world_to_pixel_values(
                    float(star["ra"]), float(star["dec"])
                ),
            )
            data = h[1].data
            if data["FLUX"].shape[1:] != (11, 11) or not (3 < x < 7 and 3 < y < 7):
                raise ValueError("Incorrect TESS pointing or aperture")
            valid = (data["QUALITY"] == 0) & np.isfinite(data["TIME"])
            t = np.asarray(data["TIME"][valid], float)
            flux = np.asarray(data["FLUX"][valid], float)
    if len(t) < 200 or np.any(np.diff(t) <= 0):
        return None
    yy, xx = np.indices((11, 11))
    r = np.hypot(xx - x, yy - y)
    flux -= np.nanmedian(flux[:, r > 4], axis=1)[:, None, None]
    light = np.column_stack([flux[:, r <= a].sum(axis=1) for a in (1.5, 2.25)])
    ok = np.isfinite(light).all(axis=1) & (light > 0).all(axis=1)
    if ok.sum() < 200:
        return None
    t, light = t[ok], light[ok]
    box = np.floor(48 * t)
    start = np.r_[0, np.flatnonzero(np.diff(box)) + 1]
    count = np.diff(np.r_[start, len(t)])
    time = np.add.reduceat(t, start) / count
    light = np.add.reduceat(light, start, axis=0) / count[:, None]
    if len(time) < 200 or np.ptp(time) < 10:
        return None
    # Remove long trends separately on each side of downlink gaps.
    for block in np.split(
        np.arange(len(time)), np.flatnonzero(np.diff(time) > 0.5) + 1
    ):
        light[block] /= median_filter(light[block], (121, 1), mode="nearest")
    return time, light, (t, flux[ok], x, y)


def location(pixels, prediction):
    """Difference-image centroid near a repeated dip. A diagnostic, never a host ID."""
    t, flux, x, y = pixels
    p, d, t0 = prediction
    offset = t - t0 - np.rint((t - t0) / p) * p
    inside = abs(offset) < 0.45 * d
    side = (abs(offset) > 0.85 * d) & (abs(offset) < min(2 * d, 0.45 * p))
    if min(inside.sum(), side.sum()) < 12:
        return None
    diff = np.nanmedian(flux[side], axis=0) - np.nanmedian(flux[inside], axis=0)
    yy, xx = np.indices(diff.shape)
    r = np.hypot(xx - x, yy - y)
    diff -= np.nanmedian(diff[r > 4])
    weight = np.where(r < 3.5, np.maximum(diff, 0), 0)
    if not np.isfinite(weight.sum()) or weight.sum() <= 0:
        return None
    return round(
        float(
            np.hypot(
                np.average(xx - x, weights=weight), np.average(yy - y, weights=weight)
            )
        ),
        3,
    )


def period(t, y, known=None):
    bls = BoxLeastSquares(t, y)
    durations = [0.05, 0.09, 0.13, 0.17]
    if known:
        p = [known]
    else:
        p = bls.autoperiod(
            durations, minimum_period=0.4, maximum_period=4.0, frequency_factor=3
        )
    fit = bls.power(p, durations, oversample=10)
    i = fit.power.argmax()
    return [float(col[i]) for col in (fit.period, fit.duration, fit.transit_time)]


def repeat(t, light, prediction):
    """Measure complete cycles at the predicted center. Never retune on a later sector."""
    p, d, t0 = prediction
    cycles = np.rint((t - t0) / p).astype(int)
    phase = t - t0 - cycles * p
    depths = []
    for n in np.unique(cycles):
        inside = (cycles == n) & (np.abs(phase) < d * 0.5)
        baseline = (cycles == n) & (np.abs(phase) < min(0.45 * p, 2.5 * d))
        left = baseline & (phase < -0.85 * d)
        right = baseline & (phase > 0.85 * d)
        if min(inside.sum(), left.sum(), right.sum()) >= 2:
            depths.append(
                np.median(light[left | right], axis=0) - np.mean(light[inside], axis=0)
            )
    if len(depths) < 3:
        return dict(events=len(depths), repeat=False)
    a = np.asarray(depths)
    mean = a.mean(axis=0)
    std = a.std(axis=0, ddof=1) / np.sqrt(len(a))
    return dict(
        events=len(a),
        depth_ppm=np.rint(mean * 1e6).astype(int).tolist(),
        error_ppm=np.rint(std * 1e6).astype(int).tolist(),
        repeat=bool(
            np.all((std > 0) & (mean > 5 * std) & ((a > 0).mean(axis=0) >= 0.7))
        ),
    )


def tess(lab, refs, star):
    base = f"ra={star['ra']}&dec={star['dec']}"
    rows = json.loads(lab.fetch(refs, CUT + "sector?" + base))["results"]
    choices = {}
    for r in rows:
        s, a, b = [int(r[k]) for k in ("sector", "camera", "ccd")]
        if s <= 0 or not 1 <= a <= 4 or not 1 <= b <= 4:
            raise ValueError("Bad sector identifier")
        choices[s] = min(choices.get(s, (a, b)), (a, b))
    sectors = sorted(choices)
    if len(sectors) > 8:
        sectors = [sectors[j] for j in np.linspace(0, len(sectors) - 1, 8, dtype=int)]
    prediction = None
    records = []
    for s in sectors:
        a, b = choices[s]
        raw = lab.fetch(
            refs, CUT + "astrocut?" + base + f"&x=11&y=11&units=px&sector={s}"
        )
        curve = aperture(raw, star, s, a, b)
        item = dict(sector=s, camera=a, ccd=b, bins=0)
        records.append(item)
        if curve is None:
            continue
        t, y, pixels = curve
        free = period(t, y[:, 0])
        item.update(
            bins=len(t), free_days=round(free[0], 6), training=prediction is None
        )
        if prediction is None:
            prediction = (
                period(t, y[:, 0], star["eclipse_days"])
                if star.get("eclipse_days")
                else free
            )
        item.update(repeat(t, y, prediction))
        if item["repeat"]:
            item["offset_px"] = location(pixels, prediction)
            opposite = [prediction[0], prediction[1], prediction[2] + prediction[0] / 2]
            item["half_phase"] = repeat(t, y, opposite)
    return dict(
        prediction=prediction,
        prior_period=bool(star.get("eclipse_days")),
        sectors=records,
        available=len(choices),
        repeated=sum(v.get("repeat", False) and not v["training"] for v in records),
    )


def analyze(lab, refs, e, unit):
    star = e["deep"]["gaia"]
    sid = star["source_id"]
    if sid != unit["source"] or e["row"]["source_id"] != sid:
        raise ValueError("Different field target")
    inputs = []
    rows, _ = gaia_epochs.golden(int(sid), inputs, lab.fetch, spectroscopy=True)
    if not inputs or any(
        v["sha256"] not in {r["sha256"] for r in refs} for v in inputs
    ):
        raise ValueError("Unpinned velocity series")
    rv = velocity(e, unit, rows)
    field = context(lab, refs, star)
    mass = field["mass"]
    checks = tess(lab, refs, star)
    holds = []
    if mass["flag"]:
        holds.append("Gaia NSS mass-table warnings " + mass["flag"])
    if mass["fluxratio_upper"] and anomalies.number(mass, "fluxratio_upper") < 0:
        holds.append("Even the upper fitted light ratio is negative")
    if rv["nominal_p"] < 0.01:
        holds.append("Excess velocity residuals under nominal Gaia errors")
    if rv["worst_delta"] < 25:
        holds.append("Single-visit sensitivity in velocity support")
    if (
        any(v["delta_g"] < 0 and v["arcsec"] < 42 for v in field["neighbors"])
        or field["field_capped"]
    ):
        holds.append("Confused TESS aperture")
    if not any(
        v.get("events", 0) >= 3 and not v["training"] for v in checks["sectors"]
    ):
        holds.append("No usable later TESS test")
    if checks["repeated"]:
        holds.append("Repeated short-period dimming in the TESS field")
    best = e["solution"]["models"][0]
    for xp in field["xp"]:
        if xp["mass_gspphot"] and float(xp["mass_gspphot"]) > 0:
            xp["alternative_mass"] = anomalies.mass(
                best["axis_mas"],
                best["parallax_mas"] - float(e["row"]["tentative_parallax_bias"]),
                best["days"],
                float(xp["mass_gspphot"]),
            )
        if xp["radius_gspphot"] and star.get("eclipse_days"):
            # Kepler's third law with radii in solar units, assuming the proposed pair.
            axis = 4.2083 * (
                (float(mass["m1"]) + float(mass["m2"])) * star["eclipse_days"] ** 2
            ) ** (1 / 3)
            xp["short_axis_solar"] = round(axis, 3)
            if float(xp["radius_gspphot"]) >= axis:
                holds.append(
                    "Estimated stellar radius exceeds short-period orbital separation"
                )
    return dict(field=field, velocity=rv, tess=checks, holds=holds)


def wanted(e):
    deep = e.get("deep", {})
    return (
        deep.get("extended")
        and not deep["register"]
        and deep["velocity"]["status"] == "Consistent with fixed orbit"
        and "field_check" not in e
    )


def schedule(c, enqueue):
    count = 0
    for (
        target,
        key,
    ) in c.execute("""select target,digest from lab_result where lane='Companions'
             and task is not null and state in ('review','incomplete','queued')""").fetchall():
        e = lab_review.packet(c, key)["evidence"]
        if wanted(e):
            count += enqueue(
                c,
                "FieldChecks",
                target,
                e["assessment"]["stressed_solar"],
                dict(parent=key),
            )
    return count


def process(c, lab, target, parent):
    doc = lab_review.packet(c, parent)
    e = doc["evidence"]
    if doc["program"] != "Companions" or doc["target"] != target or not wanted(e):
        raise ValueError("Wrong companion evidence")
    unit = lab_review.task_for(c, parent)
    refs = doc["inputs"]
    report = analyze(lab, refs, e, unit)
    e["field_check"] = dict(report, parent=parent)
    e["blockers"] = [*e["blockers"], *report["holds"]]
    state = "incomplete" if e["blockers"] else "review"
    with c:
        c.execute("begin immediate")
        lab_review.packet(c, parent)
        lab_review.save(c, "Companions", target, state, doc["summary"], e, refs, unit)
        c.execute(
            "delete from lab_queue where lane='FieldChecks' and target=?", (target,)
        )
    print("Companion field", target, state, flush=True)
