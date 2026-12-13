"""Restricted transit and eclipse fits. Diagnostic comparisons only."""

import io
import csv
from urllib.parse import urlencode

import batman
import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares

from common import fb
import morphology
import transit
import vetting

CADENCE = 0.0204336
MODELS = ("planet", "binary", "double_period_binary")


def stellar(target, gaia, lab, refs):
    # Compare separate stellar assumptions rather than averaging discrepant radii.
    g = gaia["stellar"]
    hosts = []
    if len(target["tic"]) == 1:
        tic = target["tic"][0]
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode(
            {"-source": "IV/39/tic82", "TIC": tic, "-out": "TIC,Mass,Rad,Teff,GAIA"}
        )
        raw = lab.fetch(refs, url)
        rows = csv.DictReader(
            (
                s
                for s in io.StringIO(raw.decode())
                if s.strip() and not s.startswith("#")
            ),
            delimiter="\t",
        )
        match = [
            r
            for r in rows
            if r["TIC"].strip() == tic and r["GAIA"].strip() == gaia["source_id"]
        ]
        if len(match) == 1 and match[0]["Mass"].strip() and match[0]["Rad"].strip():
            hosts.append(
                dict(
                    source="TIC v8.2",
                    mass=float(match[0]["Mass"]),
                    radius=float(match[0]["Rad"]),
                )
            )
    if g.get("radius_flame") and (g.get("mass_flame") or hosts):
        hosts.append(
            dict(
                source="Gaia FLAME"
                if g.get("mass_flame")
                else "Gaia radius + TIC mass",
                radius=g["radius_flame"],
                mass=g.get("mass_flame") or hosts[0]["mass"],
            )
        )
    return [h for h in hosts if 0.08 < h["mass"] < 4 and 0.08 < h["radius"] < 5]


def profile(t, period, host, kind, params):
    k, b = params[:2]
    binary = kind != "planet"
    p = batman.TransitParams()
    p.per, p.t0 = period, 0.0
    p.rp = k
    p.a = (
        4.2083
        * period ** (2 / 3)
        * (host["mass"] * (1 + k if binary else 1)) ** (1 / 3)
        / host["radius"]
    )
    if p.a <= 1 + k:
        raise ValueError("Intersecting orbit")
    p.inc = np.degrees(np.arccos(b * (1 + k) / p.a))
    p.u, p.limb_dark, p.ecc, p.w = [0.38, 0.24], "quadratic", 0.0, 90.0
    kw = dict(exp_time=CADENCE, supersample_factor=11)
    t = np.ascontiguousarray(t)
    primary = 1 - batman.TransitModel(p, t, **kw).light_curve(p)
    if not binary:
        return primary
    dilution, brightness = params[2:]
    p.fp = brightness * k * k
    p.t_secondary = period / 2
    secondary = (
        1
        + p.fp
        - batman.TransitModel(p, t, transittype="secondary", **kw).light_curve(p)
    )
    return (primary + secondary) * dilution / (1 + p.fp)


def compare(a, fit, host, kind):
    p = fit["period"] * (2 if kind == "double_period_binary" else 1)
    t, y, _, noise, q = a
    x = (t - fit["epoch"] + 0.5 * p) % p - 0.5 * p
    early = q <= transit.PARAMS["last_training_quarter"]
    # Train on narrow phase bins, score every original late exposure at locked timing.
    group = np.floor((x[early] + 0.5 * p) * 1440 / 2).astype(int)
    weights = noise[early] ** -2
    w = np.bincount(group, weights)

    def average(v):
        return np.bincount(group, weights * v[early])[w > 0] / w[w > 0]

    xx, yy = average(x), average(1 - y)

    def residual(par):
        return (profile(xx, p, host, kind, par) - yy) * np.sqrt(w[w > 0])

    k = np.clip(np.sqrt(fit["depth"]["depth"] / 1e6), 0.01, 0.23)
    if kind == "planet":
        bounds = ([0.003, 0], [0.25, 0.995])
        seeds = [[k, b] for b in (0.25, 0.8)]
    else:
        bounds = ([0.10, 0, 0.001, 0.01], [1.0, 0.995, 1.0, 1.0])
        seeds = [
            [r, b, np.clip((k / r) ** 2, bounds[0][2], 0.95), bright]
            for r, b, bright in (
                (0.21, 0.3, 0.04),
                (0.42, 0.76, 0.2),
                (0.92, 0.45, 0.95),
            )
        ]
    fits_ = [
        least_squares(residual, seed, bounds=bounds, max_nfev=180) for seed in seeds
    ]
    best = min((r for r in fits_ if r.success), key=lambda r: r.cost)
    pred = profile(x, p, host, kind, best.x)
    # Positive gain means a smaller squared residual than a flat light curve.
    gain = ((1 - y) ** 2 - (1 - y - pred) ** 2) / noise**2
    gains = {
        str(int(v)): round(float(gain[q == v].sum()), 2) for v in np.unique(q[~early])
    }
    result = dict(
        kind=kind,
        period=p,
        ratio=float(best.x[0]),
        impact=float(best.x[1] * (1 + best.x[0])),
        bound=bool(best.active_mask.any()),
        late_gain=round(float(gain[~early].sum()), 2),
        quarters=gains,
    )
    if kind == "planet":
        result["radius_earth"] = round(float(best.x[0] * host["radius"] / 0.0091577), 2)
    else:
        result.update(
            light_fraction=float(best.x[2]), surface_brightness_ratio=float(best.x[3])
        )
    return result, pred


def sensitivity(a, fit, models, seed):
    # Conditional morphology experiment. Keep the real gaps, flags, quarter noise
    # and exposure integration. Rotate residuals separately in each quarter.
    rng = np.random.default_rng(seed)
    residual = a[1] - 1 + models["planet"]
    quarters = [np.flatnonzero(a[4] == q) for q in np.unique(a[4])]
    early = a[4] <= transit.PARAMS["last_training_quarter"]
    stats = {name: dict(resolved=0, measurable=0, trials=0) for name in models}
    data = a.copy()
    for _ in range(24):
        noise = np.empty_like(residual)
        for idx in quarters:
            noise[idx] = np.roll(residual[idx], rng.integers(1, len(idx)))
        for name, pred in models.items():
            data[1] = 1 + noise - pred
            tests = [
                morphology.window(
                    data[:, mask], fit["period"], fit["hours"] / 24, fit["epoch"]
                )
                for mask in (early, ~early)
            ]
            stats[name]["trials"] += 1
            stats[name]["measurable"] += int(all(tests))
            stats[name]["resolved"] += int(all(v and v["resolved"] for v in tests))
    return stats


def analyze(run, target, gaia, lab, refs):
    doc = fb.read(fb.resolve(run))
    path = fb.files(dict(curve=doc["inputs"]["curve"]))["curve"]
    with fits.open(path) as hd:
        if (
            hd[0].header["KEPLERID"] != int(target["kic"])
            or hd[0].header["HLSPID"] != "KBONUS-BKG"
        ):
            raise ValueError("Curve identity")
        a = vetting.samples(hd[1].data)
    a = a[:, np.argsort(a[0])]
    r = doc["result"]
    fit = {key: r[key] for key in ("period", "hours", "epoch")}
    early = a[4] <= transit.PARAMS["last_training_quarter"]
    fit["depth"] = transit.estimate(
        transit.events(a[:, early], fit["period"], fit["hours"] / 24, fit["epoch"])
    )
    if (fit["depth"]["depth"] or 0) <= 0:
        raise ValueError("No early dip")
    alternatives = []
    holds = []
    for host in stellar(target, gaia, lab, refs):
        results = {}
        models = {}
        try:
            for kind in MODELS:
                results[kind], models[kind] = compare(a, fit, host, kind)
        except (ValueError, FloatingPointError) as exc:
            holds.append(f"{host['source']} model comparison inconclusive ({exc})")
            continue
        planet = results["planet"]
        alt = max((results[k] for k in MODELS[1:]), key=lambda v: v["late_gain"])
        delta = round(planet["late_gain"] - alt["late_gain"], 2)
        margins = [
            planet["quarters"][k] - alt["quarters"][k] for k in planet["quarters"]
        ]
        alternatives.append(
            dict(
                host=host,
                solutions=results,
                late_margin=delta,
                minimum_without_one_quarter=round(delta - max(margins), 2),
                injection=sensitivity(a, fit, models, int(target["kic"])),
            )
        )
    if not alternatives and not holds:
        holds.append("No matched stellar mass and radius")
    if any(
        v["late_margin"] < 25
        or v["minimum_without_one_quarter"] <= 0
        or v["solutions"]["planet"]["bound"]
        or v["solutions"]["planet"]["late_gain"] <= 0
        for v in alternatives
    ):
        holds.append("Luminous binary alternatives or planet fit remain unresolved")
    return dict(
        run=run,
        curve=doc["inputs"]["curve"]["sha256"],
        timing=fit,
        hosts=alternatives,
        holds=holds,
        assumptions="Circular orbits, fixed limb darkening and phase, approximate binary mass ratio. Residual rotations test shape sensitivity only. Gains are diagnostic, not odds.",
    )
