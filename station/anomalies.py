"""Conservative screens for follow-up. No classification or novelty is inferred."""

import csv
import io
import json
import math
from collections import defaultdict

import numpy as np
from scipy.optimize import brentq


def table(data, required):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig")))
    if not reader.fieldnames or not set(required.split()) <= set(reader.fieldnames):
        raise ValueError(f"Expected columns {required}")
    rows = list(reader)
    if any(None in r or None in r.values() for r in rows):
        raise ValueError("Malformed archive row")
    return rows


def number(row, key):
    x = float(row[key])
    if not math.isfinite(x):
        raise ValueError(key)
    return x


def clean(r):
    return (
        r["blended"] == "0"
        and r["ipd_frac_multi_peak"] != ""
        and float(r["ipd_frac_multi_peak"]) <= 1
    )


def mass(axis, parallax, period, primary):
    if min(axis, parallax, period, primary) <= 0:
        raise ValueError("Nonphysical mass input")
    function = (axis / parallax) ** 3 / (period / 365.25) ** 2
    return round(
        brentq(
            lambda m: m**3 / (m + primary) ** 2 - function,
            0,
            function + 2 * primary + 1,
        ),
        4,
    )


def assess(r):
    def f(key):
        return number(r, key)

    p = f("period")
    par = f("parallax") - f("tentative_parallax_bias")
    a = f("semi_major_axis")
    low = a - 3 * f("semi_major_axis_error")
    stress = mass(
        low, par + 3 * f("parallax_error"), p + 3 * f("period_error"), f("m1_lower")
    )
    holds = []
    if not clean(r):
        holds.append("Blend or multiple peaks")
    if par < 10 * f("parallax_error"):
        holds.append("Parallax precision")
    if abs(p - 365.25) < 20:
        holds.append("Annual period")
    if not r["astro_scanangle_ampl35_over_error"]:
        holds.append("Missing scan-angle diagnostic")
    elif f("astro_scanangle_ampl35_over_error") >= 5:
        holds.append("Scan-angle modulation")
    if f("eccentricity") > 0.8 or p > 1826:
        holds.append("Periastron coverage needs review")
    return dict(
        bias_corrected_mas=round(par, 6),
        mass_solar=mass(a, par, p, f("m1")),
        stressed_solar=stress,
        flags=holds,
    )


def work_unit(data, r):
    sid = r["source_id"]
    groups = defaultdict(list)
    if isinstance(data, bytes) and data.lstrip().startswith(b"{"):
        raw = json.loads(data)
        if str(raw["gaia_dr4"]["source_id"]) != sid:
            raise ValueError("Wrong bundle")
        a = raw["raw_epoch_astrometry"]
        names = (
            "t_rel_j2017p5_days",
            "scan_pos_angle_deg",
            "parallax_factor_al",
            "centroid_pos_al_mas",
            "centroid_pos_error_al_mas",
        )
        for key, *values in zip(
            a["transit_index"], *(a[k] for k in names), strict=True
        ):
            groups[key].append(values)
    else:
        rows = (
            table(data, "source_id transit_id used_by_agis_al")
            if isinstance(data, bytes)
            else data
        )
        if not 1 <= len(rows) <= 600:
            raise ValueError("No complete DR4 visit series")
        seen = set()
        for row in rows:
            if str(row["source_id"]) != sid:
                raise ValueError("Wrong epoch source")
            transit = int(row["transit_id"])
            if transit in seen:
                raise ValueError("Duplicate DR4 transit")
            seen.add(transit)

            def seq(key, row=row):
                v = row[key]
                if isinstance(v, str):
                    return v.strip("(){}[]").split(",")
                if len(v) != 10:
                    raise ValueError("Incomplete DR4 CCD array")
                return v

            for keep, t, angle, pos, err in zip(
                *(
                    seq(k)
                    for k in (
                        "used_by_agis_al",
                        "obs_time_tcb",
                        "scan_pos_angle",
                        "centroid_pos_al",
                        "centroid_pos_error_al",
                    )
                ),
                strict=True,
            ):
                flag = str(keep).strip().lower()
                if flag in ("false", "f", "0"):
                    continue
                if flag not in ("true", "t", "1") or not float(err) > 0:
                    raise ValueError("Invalid DR4 CCD flag or weight")
                groups[transit].append(
                    [
                        (float(t) + float(row["obs_time_bary_corr"])) / 8.64e13
                        - 2739.375,
                        float(angle),
                        float(row["parallax_factor_al"]),
                        float(pos),
                        float(err),
                    ]
                )
    visits = []
    for group in groups.values():
        d = np.asarray(group, dtype=float)
        if not np.isfinite(d).all() or np.any(d[:, 4] <= 0):
            raise ValueError("Invalid CCD samples")
        w = d[:, 4] ** -2
        values = np.average(d[:, :4], axis=0, weights=w)
        values[1] = np.angle(np.sum(w * np.exp(1j * np.deg2rad(d[:, 1]))), deg=True)
        visits.append(values.tolist() + [math.sqrt(1 / w.sum() + 0.03**2)])
    return dict(
        algorithm="gaia-al-v1",
        visits=sorted(visits),
        source=sid,
        period=number(r, "period"),
    )


def orbit_flags(r, solution):
    report = assess(r)
    flags = report["flags"]
    if solution["delta_chi2"] < 25 or solution["worst_deleted_delta"] < 9:
        flags.append("Competing orbit")
    if solution["catalog_offset_cycles"] > 0.15:
        flags.append("Different period favored")
    best = solution["models"][0]
    if best["days"] > solution["span_days"]:
        flags.append("Less than one cycle")
    if best["chi2"] > 4 * (solution["visits"] - 12):
        flags.append("Poor residuals")
    plx = best["parallax_mas"] - number(r, "tentative_parallax_bias")
    if plx > 0:
        report["fit_mass_solar"] = mass(
            best["axis_mas"], plx, best["days"], number(r, "m1")
        )
    else:
        flags.append("Nonpositive fit parallax")
    return report


def split_photometry(data):
    tests, frames, central = [], {}, {}
    for r in table(data, "band half sky_order frames point_mjy upper_star_mjy"):
        if r["band"] != "W3":
            continue
        scores = {}
        for model in ("point", "broad"):
            flux = number(r, model + "_mjy")
            scores[model] = round(
                (flux - number(r, "upper_star_mjy"))
                / math.hypot(number(r, model + "_err_mjy"), 0.045 * flux),
                3,
            )
        tests.append(scores)
        if (
            r["sky_order"] == "1"
            and number(r, "dx_arcsec") == number(r, "dy_arcsec") == 0
        ):
            frames[r["half"]] = set(r["frames"].split())
            central[r["half"]] = scores
    if (
        set(frames) != {"A", "B"}
        or not all(frames.values())
        or frames["A"] & frames["B"]
    ):
        raise ValueError("Need disjoint image halves")
    return dict(
        central=central,
        variants=len(tests),
        above_three={m: sum(t[m] >= 3 for t in tests) for m in ("point", "broad")},
        repeated=all(t["point"] >= 3 for t in central.values()),
    )


def wise_color(r):
    if r["cc_flags"] != "0000" or r["ext_flg"] != "0" or r["nb"] != "1":
        return None
    w1, w2, w3 = [number(r, f"w{i}mpro") for i in (1, 2, 3)]
    color = w2 - w3
    error = math.hypot(number(r, "w2sigmpro"), number(r, "w3sigmpro"), 0.05)
    if (
        8 < w1 < 14
        and w2 > 7
        and -0.2 < w1 - w2 < 0.6
        and number(r, "w3snr") >= 8
        and number(r, "w3rchi2") < 2
        and color > max(0.8, 6 * error)
    ):
        return round(color, 3)


def counterpart(r, sources):
    # Gaia positions are at their reference epoch. Project to the AllWISE epoch.
    near = []
    for g in sources:
        dt = 2010.5 - number(g, "ref_epoch")
        dx = (
            ((number(g, "ra") - number(r, "ra") + 180) % 360 - 180)
            * 3600
            * math.cos(math.radians(number(r, "dec")))
        )
        dy = (number(g, "dec") - number(r, "dec")) * 3600
        sep = math.hypot(
            dx + dt * float(g["pmra"] or 0) / 1000,
            dy + dt * float(g["pmdec"] or 0) / 1000,
        )
        if sep < 7:
            near.append((sep, g))
    if len(near) != 1 or near[0][0] > 1.5 or not clean(near[0][1]):
        return None
    sep, g = near[0]
    if not all(
        g[k]
        for k in (
            "parallax",
            "tentative_parallax_bias",
            "parallax_error",
            "pmra",
            "pmdec",
            "phot_g_mean_mag",
        )
    ):
        return None
    plx = number(g, "parallax") - number(g, "tentative_parallax_bias")
    if plx <= 10 * number(g, "parallax_error"):
        return None
    abs_g = number(g, "phot_g_mean_mag") + 5 * math.log10(plx) - 10
    if abs_g < 3:
        return None
    return dict(
        source_id=g["source_id"],
        separation_arcsec=round(sep, 3),
        absolute_g=round(abs_g, 3),
    )


def wise_visits(rows):
    groups = defaultdict(list)
    for r in rows:
        if (
            r["cc_flags"][:2] == "00"
            and r["ph_qual"][:2] == "AA"
            and float(r["qual_frame"] or 0) >= 5
            and float(r["qi_fact"] or 0) >= 0.9
        ):
            groups[int(number(r, "mjd") // 30)].append(number(r, "w2mpro"))
    med = [float(np.median(v)) for v in groups.values() if len(v) >= 4]
    return dict(
        months=len(med), w2_range_mag=round(max(med) - min(med), 4) if med else None
    )


def dimming(times, values):
    """Night medians protect against dense bursts of correlated exposures."""
    nights = defaultdict(list)
    for date, mag in zip(times, values, strict=True):
        if date and mag and math.isfinite(date) and math.isfinite(mag):
            nights[int(date)].append(mag)
    if len(nights) < 15:
        return dict(nights=len(nights), event=None, reason="Insufficient coverage")
    days = sorted(nights)
    y = np.array([np.median(nights[d]) for d in days])
    baseline = np.median(y)
    noise = max(0.015, 1.4826 * np.median(abs(y - baseline)))
    low = np.flatnonzero(y - baseline >= max(0.45, 7 * noise))
    events = []
    for group in np.split(low, np.flatnonzero(np.diff(low) > 1) + 1):
        if len(group) < 2 or days[group[-1]] - days[group[0]] < 2 or group[0] < 8:
            continue
        before, after = y[: group[0]], y[group[-1] + 1 :]
        if np.median(abs(before - baseline)) > 3 * noise:
            continue
        events.append(
            dict(
                first=days[group[0]],
                last=days[group[-1]],
                nights=len(group),
                depth_mag=round(float(np.median(y[group]) - baseline), 4),
                recovered=bool(np.sum(abs(after - baseline) < 3 * noise) >= 3),
            )
        )
    return dict(
        nights=len(days),
        first=days[0],
        last=days[-1],
        scatter=round(float(noise), 4),
        event=max(events, key=lambda e: e["depth_mag"], default=None),
    )


def gaia_dip(data, sid):
    item = json.loads(data)
    if str(item["source_id"]) != sid:
        raise ValueError("Gaia ID mismatch")
    c = item["columns"]
    checks = {}
    for band in ("g", "rp", "bp"):
        keys = ["bjd_tdb_" + band, band + "_mag", band + "_mag_err", "q_" + band]
        valid = [
            (t, m)
            for t, m, e, q in zip(*(c[k] for k in keys), strict=True)
            if q == 0 and e and 0 < e < 0.1
        ]
        checks[band] = dimming([t for t, m in valid], [m for t, m in valid])
    return checks


def overlap(a, b):
    return bool(a and b and max(a["first"], b["first"]) <= min(a["last"], b["last"]))


def dropout(rows):
    """Require sufficiently deep non-detections after a stable measured g baseline."""
    # Simultaneous camera measurements can have identical time stamps.
    obs = [
        (number(r, "bjd"), r) for r in rows if r["band"] == "g" and r["quality"] == "0"
    ]
    detections = [
        (d, number(r, "mag"))
        for d, r in obs
        if r["detected"] == "1"
        and r["mag"]
        and r["mag_err"]
        and 0 < float(r["mag_err"]) < 0.1
    ]
    baseline = dimming([d for d, m in detections], [m for d, m in detections])
    if len({int(d) for d, m in detections}) < 30 or baseline["scatter"] > 0.12:
        return baseline, None
    ref = float(np.median([m for d, m in detections]))
    last = max(d for d, r in obs if r["detected"] == "1")
    deep = sorted(
        {
            int(d)
            for d, r in obs
            if d > last
            and r["detected"] == "0"
            and r["limit"]
            and float(r["limit"]) > ref + 1
        }
    )
    if len(deep) < 4 or deep[-1] - deep[0] < 14:
        return baseline, None
    return baseline, dict(
        baseline_mag=round(ref, 3), last_detection=last, deep_nights=deep
    )
