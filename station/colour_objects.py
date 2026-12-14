"""Conservative, directly linked source records and exploratory cross-survey contrasts."""

import math
from collections import defaultdict
from itertools import combinations
import numpy as np
import colour_model as model
from scipy.optimize import nnls

ORDER = (
    "DESI",
    "target",
    "Gaia DR3",
    "Pan-STARRS",
    "GALEX",
    "Chandra",
    "LoTSS DR3",
    "VLASS",
    "XMM-Newton",
    "NVSS",
    "eROSITA",
    "ATLAS variables",
)
RADIO = {
    "LoTSS DR3": ("total_flux", "e_total_flux"),
    "NVSS": ("flux_20_cm", "flux_20_cm_error"),
    "VLASS": ("Ftot", "e_Ftot"),
}
XRAY = {
    "Chandra": ("b_flux_ap", None),
    "XMM-Newton": ("ep_flux", "ep_flux_error"),
    "eROSITA": ("b1_flux", "b1_flux_error"),
}


def number(d, k):
    try:
        x = float(d[k])
        if math.isfinite(x):
            return x
    except (KeyError, TypeError, ValueError):
        pass
    return None


def magnitude(d, k):
    value = number(d, k)
    return value if value is not None and 8 < value < 30 else None


def log_flux(name, row):
    d = row["data"]
    f, e = (RADIO | XRAY)[name]
    flux = number(d, f)
    if not flux or flux <= 0:
        return None
    if name == "VLASS" and (number(d, "DupFlag") != 0 or number(d, "QualFlag") != 0):
        return None
    if name == "LoTSS DR3" and (number(d, "majax") or 100) > 15:
        return None
    expected = ("mJy",) if name in RADIO else ("erg/s/cm^2", "erg/cm^2/s")
    if row["units"].get(f) not in expected:
        return None
    if e:
        err = number(d, e)
        if not err or err <= 0 or flux / err < 5:
            return None
        sigma = err / flux / math.log(10)
    else:
        if (number(d, "significance") or 0) < 5:
            return None
        sigma = 0.0  # No error column in this product. Apply a scatter floor below.
    return math.log10(flux), sigma


def reliable(d, k):
    return 0 < (number(d, k) or 0) < 0.22


def uv(d, b):
    return (
        magnitude(d, b + "UVmag")
        if number(d, b + "afl") == 0 and reliable(d, "e_" + b + "UVmag")
        else None
    )


def contrasts(obj):
    """Metric-specific cohorts. No upper limits, missing bands or epoch differences imputed."""
    rows = obj["members"]
    result = []

    def add(channel, label, value, error=0, unit="mag"):
        result.append(
            dict(
                channel=channel,
                metric=label,
                value=float(value),
                error=float(error),
                unit=unit,
            )
        )

    optical = None
    if "Pan-STARRS" in rows:
        d = rows["Pan-STARRS"]["data"]
        if (number(d, "nDetections") or 0) >= 10:
            mags = {b: magnitude(d, b + "MeanPSFMag") for b in "grizy"}
            for a, b in zip("griz", "rizy"):
                if (
                    mags[a]
                    and mags[b]
                    and reliable(d, a + "MeanPSFMagErr")
                    and reliable(d, b + "MeanPSFMagErr")
                ):
                    add(
                        "Optical",
                        f"PS1 {a} − {b}",
                        mags[a] - mags[b],
                        math.hypot(
                            number(d, a + "MeanPSFMagErr"),
                            number(d, b + "MeanPSFMagErr"),
                        ),
                    )
            optical = mags["r"] if reliable(d, "rMeanPSFMagErr") else None
            opt_err = number(d, "rMeanPSFMagErr")
    if "GALEX" in rows:
        d = rows["GALEX"]["data"]
        f, n = uv(d, "F"), uv(d, "N")
        if f and n:
            add(
                "Ultraviolet",
                "GALEX FUV − NUV",
                f - n,
                math.hypot(number(d, "e_FUVmag"), number(d, "e_NUVmag")),
            )
        if n and optical:
            add(
                "Ultraviolet",
                "GALEX NUV − PS1 r",
                n - optical,
                math.hypot(number(d, "e_NUVmag"), opt_err),
            )
    logs = {k: x for k in (*RADIO, *XRAY) if k in rows and (x := log_flux(k, rows[k]))}
    for a, b in combinations(logs, 2):
        channel = "Radio" if b in RADIO else "X-ray" if a in XRAY else "Radio / X-ray"
        add(
            channel,
            f"log {a} / {b}",
            logs[a][0] - logs[b][0],
            math.hypot(logs[a][1], logs[b][1]),
            "dex",
        )
    optical_key = "PS1"
    if obj.get("desi"):
        row = obj["desi"]
        optical = 22.5 - 2.5 * math.log10(row["flux"][1])
        opt_err = 2.5 / math.log(10) / row["flux"][1] / math.sqrt(row["ivar"][1])
        optical_key = "DESI " + row["kind"]
        if "GALEX" in rows and (n := uv(rows["GALEX"]["data"], "N")):
            d = rows["GALEX"]["data"]
            add(
                "Ultraviolet",
                "GALEX NUV − " + optical_key + " r",
                n - optical,
                math.hypot(number(d, "e_NUVmag"), opt_err),
            )
    if optical:
        for name, (log, error) in logs.items():
            # Optical AB flux density in mJy. X-ray energy flux remains in cgs.
            add(
                "Radio / optical" if name in RADIO else "X-ray / optical",
                f"log {name} / {optical_key} r",
                log - (math.log10(3631000) - 0.4 * optical),
                math.hypot(error, 0.4 * opt_err),
                "dex",
            )
    return result


def assemble(products, pairs, selected):
    # Anchor first, then require all links within the group. Never transitively
    # merge two neighbours through a low-resolution intermediate detection.
    edges = defaultdict(dict)
    rejected = 0
    for g in pairs:
        for p in g["pairs"]:
            if g["capped"] or p["ambiguous"] or p.get("posterior", 0) < 0.99:
                rejected += 1
                continue
            a = (g["left"], p["a"])
            b = (g["right"], p["b"])
            edges[a][b] = edges[b][a] = p
    used = set()
    objects = []
    for name in ORDER:
        product = products.get(name, {})
        if product.get("capped"):
            continue
        for i, row in enumerate(product.get("rows", [])):
            anchor = (name, i)
            if name == "Gaia DR3" and anchor not in edges:
                continue
            if anchor in used:
                continue
            group = [anchor]
            for other in sorted(edges[anchor], key=lambda q: (ORDER.index(q[0]), q[1])):
                if other in used or not all(other in edges[v] for v in group):
                    rejected += 1
                    continue
                group.append(other)
            used.update(group)
            members = {}
            for k, j in group:
                block = products[k]
                members[k] = dict(
                    block["rows"][j],
                    index=j,
                    units=block.get("units", {}),
                    arcsec=edges[anchor].get((k, j), {}).get("arcsec", 0.0),
                    link=edges[anchor].get((k, j)),
                )
            key = name + ":" + row["id"]
            obj = dict(key=key, ra=row["ra"], dec=row["dec"], members=members)
            if name == "DESI" and row["id"] in selected:
                obj["desi"] = selected[row["id"]]
            if "target" in members:
                wise = products.get("NEOWISE")
                if wise and not wise.get("capped"):
                    obj["wise"] = wise["rows"]
                obj["apertures"] = {
                    k: v for k, v in products.items() if k.startswith("SPHEREx ")
                }
            obj["features"] = contrasts(obj)
            if (
                obj["features"]
                or "desi" in obj
                or len(group) > 1
                or "target" in members
            ):
                objects.append(obj)
    return objects, rejected


def rank(objects, bank):
    """Compare each position with measurements outside its own field."""
    colours = model.Peers(
        [(f["id"], [o["desi"] for o in rows if "desi" in o][:512]) for f, rows in bank]
    )
    values = defaultdict(list)
    origins = defaultdict(set)
    known = set()
    for f, rows in bank:
        for o in rows:
            aliases = {(k, v["id"]) for k, v in o["members"].items()}
            if known & aliases:
                continue
            known.update(aliases)
            for item in o["features"]:
                key = item["metric"]
                values[key].append(item["value"])
                origins[key].add(f["id"])
    ref = {}
    for k, vs in values.items():
        if len(vs) >= 32 and len(origins[k]) >= 3:
            median = float(np.median(vs))
            ref[k] = (
                median,
                float(np.median(abs(np.array(vs) - median))) * 1.4826,
                len(vs),
                len(origins[k]),
            )
    counts = defaultdict(lambda: [0, 0, 0])
    scores = []
    for index, obj in enumerate(objects):
        evidence = []

        def check(channel, detail, evidence=evidence):
            count = counts[channel]
            count[0] += 1
            if detail:
                count[1] += 1
                if detail["score"] >= 4:
                    count[2] += 1
                    evidence.append(detail)

        if "desi" in obj:
            check("DESI colours", model.explanation(obj["desi"], colours))
        for feat in obj["features"]:
            detail = None
            if feat["metric"] in ref:
                med, spread, n, nfields = ref[feat["metric"]]
                scale = max(0.15, spread)
                z = abs(feat["value"] - med) / math.hypot(feat["error"], scale)
                detail = dict(
                    feat, score=z, peers=n, fields=nfields, center=med, spread=scale
                )
            check(feat["channel"], detail)
        if evidence:
            scores.append(
                dict(
                    key=obj["key"],
                    index=index,
                    ra=obj["ra"],
                    dec=obj["dec"],
                    sources=list(obj["members"]),
                    reasons=sorted(evidence, key=lambda v: -v["score"]),
                )
            )
    return sorted(scores, key=lambda s: -s["reasons"][0]["score"]), dict(counts)


def epochs(obj):
    """Retain observing times, never assign a catalogue epoch to a flux."""
    events = []
    for date in obj["members"].get("DESI", {}).get("spectroscopy_mjd", []):
        events.append(dict(mjd=date, band="DESI spectrum"))
    for product in obj.get("apertures", {}).values():
        if product["rows"] and "error_mjy" in product["rows"][0]["data"]:
            data = product["rows"][0]["data"]
            events.append(
                dict(
                    mjd=product["mjd"],
                    obs=product["obs"],
                    band="SPHEREx",
                    um=product["wavelength_um"],
                    width=product["bandwidth_um"],
                    release=product["release"],
                    value=data["aperture_mjy"],
                    error=data["error_mjy"],
                    unit="mJy",
                )
            )
    for row in obj.get("wise", []):
        for k in ("w1", "w2"):
            d = row["data"]
            if k + "mpro" not in d:
                continue
            events.append(
                dict(
                    mjd=d["mjd"],
                    band=k.upper(),
                    value=d[k + "mpro"],
                    error=d[k + "sigmpro"],
                    flux_limit=d[k + "sigmpro"] is None,
                    unit="Vega mag",
                )
            )
    return events


def spectrum(samples):
    """Inverse-variance aperture spectrum. Never count reprocessed exposures twice."""
    unique = {}
    for p in sorted(samples, key=lambda s: s["release"]):
        unique.setdefault(p["obs"], p)
    bins = []
    for p in sorted(unique.values(), key=lambda s: s["um"]):
        if (
            not bins
            or p["um"] - bins[-1][0]["um"] > min(p["width"], bins[-1][0]["width"]) / 2
        ):
            bins.append([])
        bins[-1].append(p)
    points = []
    for group in bins:
        weights = np.array([1 / q["error"] ** 2 for q in group])
        um, value = np.average(
            [[q["um"], q["value"]] for q in group], axis=0, weights=weights
        )
        points.append(
            dict(
                um=float(um),
                mjy=float(value),
                error=float(1 / np.sqrt(weights.sum())),
                exposures=len(group),
            )
        )
    result = dict(points=points)
    if len(points) >= 4 and points[-1]["um"] > 1.5 * points[0]["um"]:
        # Fit F_nu = A * (wavelength / 2um)^s directly in flux, retaining
        # negative observations. No line significance or classification.
        x, y, error = np.array([[q["um"], q["mjy"], q["error"]] for q in points]).T
        grid = np.linspace(-5, 6, 441)
        design = (x[None, :] / 2) ** grid[:, None] / error
        scale = np.maximum(0, (design @ (y / error)) / np.sum(design**2, axis=1))
        chi = np.sum((y / error - design * scale[:, None]) ** 2, axis=1)
        j = int(np.argmin(chi))
        if scale[j] > 0 and 0 < j < len(grid) - 1:
            result["continuum"] = dict(
                slope=float(grid[j]),
                mjy_at_2um=float(scale[j]),
                chi2=float(chi[j]),
                dof=len(x) - 2,
            )
        if len(points) >= 5:
            # Sparse observer-frame templates, not fitted stellar temperatures.
            def template(T):
                values = x**-3 / np.expm1(14387.77 / (x * T))
                return values / values.max() / error

            candidates = []
            for star in (3200, 5000, 8000, 15000):
                photosphere = template(star)
                single = nnls(photosphere[:, None], y / error)[1] ** 2
                for dust in (500, 800, 1100, 1400):
                    weights, residual = nnls(
                        np.column_stack([photosphere, template(dust)]), y / error
                    )
                    candidates.append(
                        dict(
                            star_K=star,
                            dust_K=dust,
                            scale_mjy=weights.tolist(),
                            chi2=float(residual**2),
                            single_chi2=float(single),
                        )
                    )
            result["thermal"] = min(candidates, key=lambda c: c["chi2"])
            result["best_star_chi2"] = min(c["single_chi2"] for c in candidates)
    return result


def correlated_step(t, y, e):
    """Compare a stationary exponential Gaussian process to the same process
    with a mean shift. A descriptive grid search, no detection threshold."""
    candidates = []
    cuts = np.arange(3, len(t) - 2)
    ind = (np.arange(len(t))[:, None] >= cuts).astype(float)
    for amplitude in (0, 0.05, 0.2, 0.5):
        for tau in (0.1, 0.5, 2):
            cov = amplitude**2 * np.exp(-abs(t[:, None] - t[None, :]) / tau) + np.diag(
                e**2
            )
            lower = np.linalg.cholesky(cov)
            whiten = np.linalg.solve(lower, np.column_stack([np.ones(len(t)), y, ind]))
            intercept = whiten[:, 0]
            resid = whiten[:, 1:] - np.outer(
                intercept, intercept @ whiten[:, 1:] / (intercept @ intercept)
            )
            y0, basis = resid[:, 0], resid[:, 1:]
            delta = (y0 @ basis) / (basis**2).sum(axis=0)
            improvement = delta * (y0 @ basis)
            best = int(np.argmax(improvement))
            deviance = float(y0 @ y0 + 2 * np.log(np.diag(lower)).sum())
            candidates.append(
                (
                    deviance,
                    float(deviance - improvement[best]),
                    int(cuts[best]),
                    float(delta[best]),
                )
            )
    fit = min(candidates, key=lambda a: a[1])
    return dict(
        deviance_gain=min(c[0] for c in candidates) - fit[1],
        split=fit[2],
        step_mag=fit[3],
    )


def timeline(events):
    seen = set()
    bands = defaultdict(lambda: defaultdict(list))
    observations = []
    spectra = []
    for sample in sorted(events, key=lambda s: s["mjd"]):
        key = (sample["band"], sample.get("obs", sample["mjd"]))
        if key in seen:
            continue
        seen.add(key)
        observations.append(sample)
        if sample["band"] in ("W1", "W2"):
            if not sample.get("flux_limit"):
                bands[sample["band"]][int(sample["mjd"] // 30)].append(sample)
        elif sample["band"] == "SPHEREx":
            spectra.append(sample)
    trends = {}
    for name, months in bands.items():
        series = []
        for samples in months.values():
            if len(samples) < 4:
                continue
            x, y, e = np.array([[q["mjd"], q["value"], q["error"]] for q in samples]).T
            mag = float(np.median(y))
            err = max(
                0.03, float(np.median(e)), 1.4826 * float(np.median(abs(y - mag)))
            )
            series.append(dict(mjd=float(np.median(x)), mag=mag, error=err, n=len(x)))
        trends[name] = dict(months=series)
        if len(series) >= 6 and series[-1]["mjd"] - series[0]["mjd"] >= 365:
            t, y, e = np.array([[q["mjd"], q["mag"], q["error"]] for q in series]).T
            t = (t - t.mean()) / 365.25
            fit = np.linalg.lstsq(
                np.column_stack([t, np.ones_like(t)]) / e[:, None], y / e, rcond=None
            )[0]
            steps = [
                float(np.median(y[j:]) - np.median(y[:j])) for j in range(3, len(y) - 2)
            ]
            best = int(np.argmax(np.abs(steps)))
            gp = correlated_step(t, y, e)
            gp["split_mjd"] = series[gp.pop("split")]["mjd"]
            trends[name].update(
                gp=gp,
                mag_per_year=float(fit[0]),
                largest_step=steps[best],
                split_mjd=series[best + 3]["mjd"],
            )
    return dict(observations=observations, trends=trends, spectrum=spectrum(spectra))
