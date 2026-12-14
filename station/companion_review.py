"""Second pass on Gaia companions. Every mass assumes a dark secondary."""

import csv
import hashlib
import math
from functools import lru_cache
from urllib.parse import urlencode

import numpy as np
from scipy.optimize import minimize_scalar
from astropy.coordinates import SkyCoord
import astropy.units as u

import anomalies
import gaia_epochs
import orbit_worker
import lab_review

LIMIT = 2.0
BH = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Performance_verification/BhTwoBodyOrbit/data/BhTwoBodyOrbit.parquet"
BH_HASH = "48366622b3a75e12bd3ffa5a73100979369f42510db8a19038eefd1c104bd0f6"
SURVEYS = {
    "APOGEE DR17": ("III/286/catalog", "APOGEE,Nvis,s_HRV"),
    "LAMOST DR5": ("V/164/stellar5", "ObsID"),
}


@lru_cache(maxsize=1)
def register(raw):
    import pyarrow as pa
    import pyarrow.parquet as pq

    if hashlib.sha256(raw).hexdigest() != BH_HASH:
        raise ValueError("Revalidate revised ESA black-hole register")
    table = pq.ParquetFile(pa.BufferReader(raw)).read(
        columns=[
            "source_id",
            "gaia_black_hole_name",
            "gaia_black_hole_candidate_id",
            "confidence_level",
            "refute_reason",
            "period",
        ],
        use_threads=False,
    )
    records = {str(v["source_id"]): v for v in table.to_pylist()}
    if len(records) != table.num_rows:
        raise ValueError("Ambiguous ESA register")
    return records


def spectra(raw, table, center):
    lines = raw.decode("utf-8-sig").splitlines()
    names = {line.split("\t")[1] for line in lines if line.startswith("#Column\t")}
    if (
        f"#Name: {table}" not in lines
        or not {"RAJ2000", "DEJ2000", "HRV", "e_HRV"} <= names
        or any(
            "error" in line.lower() or "overflow" in line.lower()
            for line in lines
            if line.startswith("#INFO")
        )
    ):
        raise ValueError(f"Unverified VizieR response for {table}")
    content = [line for line in lines if line.strip() and not line.startswith("#")]
    if not content:
        return []
    if (
        len(content) < 3
        or set(content[0].split("\t")) != names
        or not content[2].startswith("---")
    ):
        raise ValueError("Incomplete spectroscopy result")
    matches = []
    for line in csv.DictReader([content[0], *content[3:]], delimiter="\t"):
        row = {k: v.strip() for k, v in line.items()}
        sky = SkyCoord(float(row["RAJ2000"]), float(row["DEJ2000"]), unit="deg")
        separation = float(center.separation(sky).arcsec)
        if not 0 <= separation <= 4.01:
            raise ValueError("Out-of-cone spectrum")
        matches.append(dict(row, separation_arcsec=round(separation, 3)))
    if len(matches) >= 30:
        raise ValueError("Truncated spectroscopy cone")
    return matches


def catalogues(lab, refs, sid):
    fields = "source_id,ra,dec,pmra,pmdec,ref_epoch,phot_g_mean_mag,bp_rp,radial_velocity,radial_velocity_error,rv_nb_transits"
    select = ",".join("g." + key for key in fields.split(","))
    stars = lab.tap(
        refs,
        lab.GAIA,
        f"""SELECT TOP 2 {select}, e.source_id AS eclipse_id, e.frequency,
            e.frequency_error, e.global_ranking FROM gaiadr4.gaia_source AS g
            LEFT OUTER JOIN gaiadr4.vari_eclipsing_binary AS e ON e.source_id=g.source_id
            WHERE g.source_id={int(sid)}""",
        fields.replace(",", " ")
        + " eclipse_id frequency frequency_error global_ranking",
    )
    if len(stars) != 1 or stars[0]["source_id"] != sid:
        raise ValueError("Unresolved DR4 spectroscopic counterpart")
    star = stars[0]
    if star["eclipse_id"]:
        if star["eclipse_id"] != sid or anomalies.number(star, "frequency") <= 0:
            raise ValueError("Inconsistent eclipsing-binary counterpart")
        star["eclipse_days"] = round(1 / float(star["frequency"]), 6)
    epoch, ra, dec, pmra, pmdec = [
        anomalies.number(star, k) for k in ("ref_epoch", "ra", "dec", "pmra", "pmdec")
    ]
    center = SkyCoord(ra, dec, unit="deg").spherical_offsets_by(
        (2000 - epoch) * pmra * u.mas, (2000 - epoch) * pmdec * u.mas
    )
    results = {}
    for name, (table, extra) in SURVEYS.items():
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode(
            {
                "-source": table,
                "-out.max": 30,
                "-c": f"{center.ra.deg:.8f}{center.dec.deg:+.8f}",
                "-c.rs": 4,
                "-out": "RAJ2000,DEJ2000,HRV,e_HRV," + extra,
            }
        )
        raw = lab.fetch(
            refs, url, validate=lambda data, table=table: spectra(data, table, center)
        )
        results[name] = spectra(raw, table, center)
    return star, results


def block_refits(unit, solution, row):
    """Refit the full search after dropping each time-ordered quarter of visits."""
    visits = sorted(unit["visits"])
    result = []
    for ix in np.array_split(np.arange(len(visits)), 4):
        keep = visits[: ix[0]] + visits[ix[-1] + 1 :]
        if len(keep) < 24 or keep[-1][0] - keep[0][0] <= 100:
            result.append(dict(removed=len(ix), stable=False))
            continue
        try:
            fit = orbit_worker.solve(dict(unit, visits=keep))
        except ValueError as exc:
            result.append(dict(removed=len(ix), stable=False, reason=str(exc)))
            continue
        best = fit["models"][0]
        drift = (
            abs(1 / best["days"] - 1 / solution["models"][0]["days"])
            * solution["span_days"]
        )
        check = anomalies.orbit_flags(row, fit)
        result.append(
            dict(
                removed=len(ix),
                days=best["days"],
                drift_cycles=round(drift, 4),
                mass_solar=check.get("fit_mass_solar"),
                flags=check["flags"],
                stable=bool(
                    drift <= 0.15
                    and not check["flags"]
                    and check.get("fit_mass_solar", 0) >= LIMIT
                ),
            )
        )
    return result


def alternatives(row):
    """Approximate light-centre displacement for a luminous single or equal pair."""
    scale = (float(row["m1"]) * (float(row["period"]) / 365.25) ** 2) ** (1 / 3)
    par = float(row["parallax"]) - float(row["tentative_parallax_bias"])
    ratio = float(row["semi_major_axis"]) / par / scale

    def ceiling(n):
        q = np.linspace(0.01, n, 2000)
        powers = np.arange(2.5, 5.01, 0.1)[:, None]
        light = n * (q / n) ** powers
        signal = np.abs(q / (1 + q) - light / (1 + light)) * (1 + q) ** (1 / 3)
        return float(signal[light <= 1].max())

    return dict(
        measured=round(ratio, 4),
        single=round(ceiling(1), 4),
        equal_pair=round(ceiling(2), 4),
        uncorrected_solar=anomalies.mass(
            *[float(row[k]) for k in ("semi_major_axis", "parallax", "period", "m1")]
        ),
    )


def orbital_velocity(unit, best, bias, times):
    """Reconstruct the two possible line-of-sight velocity curves using astrometry alone."""
    t, angle, pf, y, err = np.array(unit["visits"]).T
    angle = np.deg2rad(angle)
    proj = np.column_stack((np.sin(angle), np.cos(angle))) / err[:, None]
    base = np.column_stack((proj, proj * t[:, None] / 365.25, pf / err))
    e, p = best["e"], best["days"]

    def anomaly(days, phase):
        mean = 2 * np.pi * days / p + phase
        a = mean.copy()
        for _ in range(14):
            a -= (a - e * np.sin(a) - mean) / (1 - e * np.cos(a))
        return a

    def solve(phase):
        a = anomaly(t, phase)
        design = np.column_stack(
            (
                base,
                proj * (np.cos(a) - e)[:, None],
                proj * (math.sqrt(1 - e * e) * np.sin(a))[:, None],
            )
        )
        coeff, _, rank, _ = np.linalg.lstsq(design, y / err, rcond=None)
        if rank != 9:
            raise ValueError("Degenerate velocity projection")
        return np.sum((design @ coeff - y / err) ** 2), coeff

    step = 2 * np.pi / 64
    start = min(np.arange(64) * step, key=lambda a: solve(a)[0])
    phase = minimize_scalar(
        lambda a: solve(a)[0], bounds=(start - step, start + step), method="bounded"
    ).x
    chi, c = solve(phase)
    if abs(chi - best["chi2"]) > 0.1 or c[4] - bias <= 0:
        raise ValueError("Orbit reconstruction mismatch")
    # The unseen component of the two orthogonal, equal-length orbital basis vectors
    # is fixed up to reflection about the sky plane.
    m = c[5:].reshape(2, 2)
    val, basis = np.linalg.eigh(m @ m.T)
    z = basis[:, 0] * np.sqrt(val[1] - val[0]) / (c[4] - bias)
    a = anomaly(times, phase)
    return (
        2
        * np.pi
        * 149597870.7
        / (p * 86400)
        * (-z[0] * np.sin(a) + z[1] * math.sqrt(1 - e * e) * np.cos(a))
        / (1 - e * np.cos(a))
    )


def velocity_check(rows, unit, best, bias):
    if len({r["transit_id"] for r in rows}) != len(rows) or any(
        str(r["source_id"]) != unit["source"] for r in rows
    ):
        raise ValueError("Wrong or repeated RV observation")
    valid = [
        r
        for r in rows
        if r["rv_validity_flag"] is True and r["rv_assumed_sb2"] is False
    ]
    result = dict(
        total=len(rows),
        valid=len(valid),
        double_lines=any(r["rv_assumed_sb2"] for r in rows),
        status="Insufficient valid velocities",
    )
    if len(valid) < 8 or result["double_lines"]:
        return result
    dates, rv, sigma = np.array(
        [
            [r[k] for k in ("obs_time_rv", "radial_velocity", "radial_velocity_error")]
            for r in valid
        ],
        float,
    ).T
    if not np.isfinite(dates + rv + sigma).all() or min(sigma) <= 0:
        raise ValueError("Invalid DR4 velocity series")
    # RVS time is BJD(TCB) - 2455197.5. The astrometric fit uses J2017.5.
    times = dates + 2455197.5 - (2451545.0 + 17.5 * 365.25)
    pred = orbital_velocity(unit, best, bias, times)
    weight = 1 / sigma**2
    delta = rv - np.average(rv, weights=weight)
    model = pred - np.average(pred, weights=weight)
    null = float(weight @ delta**2)
    chi = float(min(weight @ (delta - model) ** 2, weight @ (delta + model) ** 2))
    result.update(
        predicted_span_kms=round(float(np.ptp(pred)), 2),
        observed_span_kms=round(float(np.ptp(rv)), 2),
        constant_chi2=round(null, 2),
        orbit_chi2=round(chi, 2),
        days=round(float(np.ptp(times)), 2),
    )
    if np.ptp(times) < best["days"] or weight @ model**2 < 25:
        result["status"] = "Insufficient phase or velocity leverage"
    elif chi > 4 * (len(valid) - 1) or chi >= null:
        result["status"] = "Velocity tension"
    elif null - chi >= 25:
        result["status"] = "Consistent with fixed orbit"
    else:
        result["status"] = "Inconclusive"
    return result


def schedule(c, enqueue):
    # Backfill the pre-stage reviews as well as newly screened sources.
    count = 0
    for target, key in c.execute("""select target,digest from lab_result
            where lane='Companions' and state in ('review','queued')""").fetchall():
        e = lab_review.packet(c, key)["evidence"]
        if "deep" not in e:
            count += enqueue(
                c,
                "Forensics",
                target,
                e["assessment"]["stressed_solar"],
                dict(parent=key),
            )
    return count


def repeated_ground_visits(catalogs):
    """Only a hint for a human to examine. Never validates an orbit."""
    entries = []
    for survey, rows in catalogs.items():
        for row in rows:
            if row["separation_arcsec"] > 1 or not row["HRV"] or not row["e_HRV"]:
                continue
            if (
                not math.isfinite(float(row["HRV"]))
                or not 0 < float(row["e_HRV"]) < 100
            ):
                continue
            entries.append((survey, row))
    apogee = [row for name, row in entries if name == "APOGEE DR17"]
    if len(apogee) == 1 and int(apogee[0].get("Nvis") or 0) >= 2:
        return True
    return (
        len(
            {
                row["ObsID"]
                for name, row in entries
                if name == "LAMOST DR5" and row.get("ObsID")
            }
        )
        >= 2
    )


def analyse(lab, refs, evidence, unit, parent):
    sid = unit["source"]
    row = evidence["row"]
    if (
        row["source_id"] != sid
        or orbit_worker.digest(unit) != evidence["solution"]["task"]
    ):
        raise ValueError("Source or task changed")
    known = register(lab.fetch(refs, BH)).get(sid)
    stress = evidence["assessment"]["stressed_solar"]
    result = dict(
        parent=parent, register=known, threshold=LIMIT, extended=stress >= LIMIT
    )
    holds = []
    if known:
        name = known["gaia_black_hole_name"] or known["gaia_black_hole_candidate_id"]
        reason = known["refute_reason"] or "already catalogued"
        holds.append(f"Gaia DR4 {name} · {reason}")
    if evidence["prior"].get("elg"):
        holds.append("Previously reported ELG object")
    if stress < LIMIT:
        holds.append("Below the current deep follow-up threshold")
    else:
        star, external = catalogues(lab, refs, sid)
        rv, version = gaia_epochs.golden(int(sid), refs, lab.fetch, spectroscopy=True)
        solution = evidence["solution"]
        folds = block_refits(unit, solution, row)
        light = alternatives(row)
        velocity = velocity_check(
            rv, unit, solution["models"][0], float(row["tentative_parallax_bias"])
        )
        result.update(
            gaia=star,
            spectra=external,
            velocity=velocity,
            pyarrow=version,
            refits=folds,
            light=light,
        )
        if not all(f["stable"] for f in folds):
            holds.append("Orbit or mass sensitive to observation coverage")
        if star["eclipse_id"]:
            holds.append(
                f"Gaia DR4 eclipsing-binary model at {star['eclipse_days']} days"
            )
        if velocity["double_lines"]:
            holds.append("Possible double-lined binary")
        if velocity["status"] != "Consistent with fixed orbit":
            holds.append(velocity["status"])
        if light["measured"] <= max(light["single"], light["equal_pair"]):
            holds.append("Simple luminous companion model remains viable")
        if evidence["prior"]["simbad"]:
            holds.append("Review existing SIMBAD identifications and references")
        if not repeated_ground_visits(external):
            holds.append(
                "No secure multi-visit ground spectroscopy match in the checked tables"
            )
    result["holds"] = holds
    if known:
        return "reference", f"Gaia register · {name} · {reason}", result
    if not result["extended"]:
        return "screened", "Orbit screened", result
    return (
        ("incomplete" if holds else "queued"),
        f"Deep check · {stress:.2f} M☉ stressed",
        result,
    )


def process(c, lab, target, parent):
    doc = lab_review.packet(c, parent)
    if (
        doc["target"] != target
        or doc["program"] != "Companions"
        or doc["disposition"] not in ("review", "queued")
    ):
        raise ValueError("Wrong precursor")
    unit = lab_review.task_for(c, parent)
    evidence = doc["evidence"]
    refs = list(doc["inputs"])
    state, summary, deep = analyse(lab, refs, evidence, unit, parent)
    evidence.update(deep=deep, blockers=deep["holds"])
    with c:
        c.execute("begin immediate")
        lab_review.packet(c, parent)
        lab_review.save(c, "Companions", target, state, summary, evidence, refs, unit)
        c.execute(
            "delete from lab_queue where lane='Forensics' and target=?", (target,)
        )
    print("Companion follow-up", target, state, summary, flush=True)
