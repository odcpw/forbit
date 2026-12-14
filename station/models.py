"""Restricted transit and eclipse fits. Diagnostic comparisons only."""

import csv
import json
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode

import morphology
import numpy as np
import transit
import vetting
from astropy.io import fits
from common import fb
from scipy.optimize import least_squares

CADENCE = 0.0204336
MODELS = ("planet", "binary", "double_period_binary")


def tic_row(data, tic):
    lines = data.decode("utf-8-sig").splitlines()
    content = [line for line in lines if line.strip() and not line.startswith("#")]
    fields = ["TIC", "Mass", "Rad", "Teff", "GAIA"]
    if (
        "#Name: IV/39/tic82" not in lines
        or len(content) != 4
        or content[0].split("\t") != fields
        or not content[2].startswith("---")
    ):
        raise ValueError("Unverified TIC table")
    values = next(csv.reader([content[-1]], delimiter="\t"))
    if len(values) != len(fields) or values[0].strip() != tic:
        raise ValueError("Unexpected TIC identity or columns")
    return dict(zip(fields, map(str.strip, values)))


def mast_row(data, tic):
    response = json.loads(data)
    rows = response.get("data") or []
    if (
        response.get("status") != "COMPLETE"
        or len(rows) != 1
        or str(rows[0].get("ID")) != tic
        or not {"GAIA", "mass", "rad"} <= rows[0].keys()
    ):
        raise ValueError("Unverified MAST TIC response")
    row = rows[0]
    return dict(GAIA=str(row["GAIA"]), Mass=row["mass"], Rad=row["rad"])


def stellar(target, gaia, lab, refs):
    # Compare separate stellar assumptions rather than averaging discrepant radii.
    g = gaia["stellar"]
    hosts = []
    if len(target["tic"]) == 1:
        tic = target["tic"][0]
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode(
            {"-source": "IV/39/tic82", "TIC": tic, "-out": "TIC,Mass,Rad,Teff,GAIA"}
        )
        source = "TIC v8.2"
        try:
            row = tic_row(
                lab.fetch(refs, url, validate=lambda data: tic_row(data, tic)), tic
            )
        except (ValueError, URLError, TimeoutError) as exc:
            if isinstance(exc, HTTPError) and exc.code == 429:
                raise
            request = dict(
                service="Mast.Catalogs.Filtered.Tic",
                params=dict(
                    columns="ID,mass,rad,Teff,GAIA",
                    filters=[dict(paramName="ID", values=[tic])],
                ),
                format="json",
                pagesize=2,
                page=1,
            )
            alternate = "https://mast.stsci.edu/api/v0/invoke?" + urlencode(
                dict(request=json.dumps(request, separators=(",", ":")))
            )
            row = mast_row(
                lab.fetch(refs, alternate, validate=lambda data: mast_row(data, tic)),
                tic,
            )
            source = "MAST TIC"
        if row["GAIA"] == gaia["source_id"] and row["Mass"] and row["Rad"]:
            hosts.append(
                dict(source=source, mass=float(row["Mass"]), radius=float(row["Rad"]))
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


def training_depth(a, fit):
    # vetting.samples stores SAP before the relative noise. The transit
    # estimator expects (time, flux, uncertainty, SAP, quarter).
    early = a[4] <= transit.PARAMS["last_training_quarter"]
    window = a[[0, 1, 3, 2, 4]][:, early]
    if not window.shape[1]:
        raise ValueError("No training quarters")
    return transit.estimate(
        transit.events(window, fit["period"], fit["hours"] / 24, fit["epoch"])
    )


def profile(t, period, host, kind, params, ecc=0.0, omega=90.0):
    import batman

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
    closest = p.a * (1 - ecc)
    if closest <= 1 + k:
        raise ValueError("Intersecting orbit")
    distance = p.a * (1 - ecc**2) / (1 + ecc * np.sin(np.radians(omega)))
    p.inc = np.degrees(np.arccos(b * (1 + k) / distance))
    p.u, p.limb_dark, p.ecc, p.w = [0.38, 0.24], "quadratic", ecc, omega
    kw = dict(exp_time=CADENCE, supersample_factor=11)
    # Even at periastron the projected separation exceeds 1+k outside
    # this longitude range. Bound time with the slowest speed (apastron).
    angle = np.arcsin((1 + k) / closest)
    half = CADENCE / 2 + period * angle / (2 * np.pi) * (1 + ecc) ** 2 / np.sqrt(
        1 - ecc**2
    )
    # t is folded about inferior conjunction into [-P/2, P/2).
    primary = np.zeros_like(t, dtype=float)
    inside = np.abs(t) <= half
    model = batman.TransitModel(p, t[inside] if inside.any() else np.array([0.0]), **kw)
    if inside.any():
        primary[inside] = 1 - model.light_curve(p)
    if not binary:
        return primary
    dilution, brightness = params[2:]
    p.fp = brightness * k * k
    p.t_secondary = model.get_t_secondary(p)
    inside = np.abs((t - p.t_secondary + period / 2) % period - period / 2) <= half
    if inside.any():
        second = batman.TransitModel(p, t[inside], transittype="secondary", **kw)
        primary[inside] += 1 + p.fp - second.light_curve(p)
    return primary * dilution / (1 + p.fp)


def compare(a, fit, host, kind, *, eccentric=None):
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
    ecc, omega = (0.0, 90.0) if eccentric is None else (0.25, eccentric[0])

    def residual(par):
        return (profile(xx, p, host, kind, par, ecc, omega) - yy) * np.sqrt(w[w > 0])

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
    if eccentric is not None:
        # One local stress fit, starting only from the circular training fit.
        ref = eccentric[1]
        seed = [ref["ratio"], ref["impact"] / (1 + ref["ratio"])]
        if kind != "planet":
            seed += [ref["light_fraction"], ref["surface_brightness_ratio"]]
        seeds = [seed]
    # Limit the optimizer itself to detached systems. A single large seed
    # must not veto other physically possible sizes for a large host.
    pericenter = (
        4.2083 * p ** (2 / 3) * host["mass"] ** (1 / 3) * (1 - ecc) / host["radius"]
    )
    limit = pericenter ** (1 if kind == "planet" else 1.5) - 1
    bounds[1][0] = min(bounds[1][0], limit - 1e-6)
    if bounds[1][0] <= bounds[0][0]:
        raise ValueError("No detached solution within the radius bounds")
    for seed in seeds:
        seed[0] = min(seed[0], bounds[1][0])
    fits_ = [
        least_squares(residual, seed, bounds=bounds, max_nfev=180) for seed in seeds
    ]
    best = min((r for r in fits_ if r.success), key=lambda r: r.cost, default=None)
    if best is None:
        raise ValueError(f"{kind} optimizer did not converge")
    pred = profile(x, p, host, kind, best.x, ecc, omega)
    if not np.isfinite(pred).all():
        raise ValueError("Non-finite eclipse profile")
    # Positive gain means a smaller squared residual than a flat light curve.
    gain = ((1 - y) ** 2 - (1 - y - pred) ** 2) / noise**2
    gains = {
        str(int(v)): round(float(gain[q == v].sum()), 2) for v in np.unique(q[~early])
    }
    result = dict(
        kind=kind,
        period=p,
        eccentricity=ecc,
        omega_deg=omega,
        training_gain=round(float(gain[early].sum()), 2),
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


def challenge(a, fit, host, circular):
    """Freeze the best training planet. Challenge it against *every* binary."""
    trials = list(circular.values())
    for kind in MODELS:
        # e sin(w) changes the durations, e cos(w) shifts the secondary.
        angles = (90, 270) if kind == "planet" else (0, 90, 180, 270)
        for angle in angles:
            result, _ = compare(a, fit, host, kind, eccentric=(angle, circular[kind]))
            trials.append(result)
    planet = max(
        (v for v in trials if v["kind"] == "planet"), key=lambda v: v["training_gain"]
    )
    binaries = [v for v in trials if v["kind"] != "planet"]
    rival = max(binaries, key=lambda v: v["late_gain"])
    # The strongest alternative may change when one quarter is deleted.
    margins = {
        q: round(
            planet["late_gain"]
            - gain
            - max(v["late_gain"] - v["quarters"][q] for v in binaries),
            2,
        )
        for q, gain in planet["quarters"].items()
    }
    return dict(
        planet=planet,
        rival=rival,
        margin=round(planet["late_gain"] - rival["late_gain"], 2),
        without_quarter=margins,
        minimum=min(margins.values(), default=None),
        eccentric_trials=trials[len(MODELS) :],
    )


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
    fit["depth"] = training_depth(a, fit)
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
            planet["late_gain"]
            - planet["quarters"][q]
            - max(
                results[k]["late_gain"] - results[k]["quarters"][q] for k in MODELS[1:]
            )
            for q in planet["quarters"]
        ]
        stress = None
        try:
            stress = challenge(a, fit, host, results)
            if (
                stress["margin"] < 25
                or not margins
                or stress["minimum"] <= 0
                or stress["planet"]["bound"]
                or stress["planet"]["late_gain"] <= 0
            ):
                holds.append(f"{host['source']} eccentric eclipse check unresolved")
        except (ValueError, FloatingPointError) as exc:
            holds.append(
                f"{host['source']} eccentric eclipse check inconclusive ({exc})"
            )
        alternatives.append(
            dict(
                host=host,
                solutions=results,
                late_margin=delta,
                minimum_without_one_quarter=round(min(margins, default=0), 2),
                stress=stress,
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
        assumptions="Fixed timing and limb darkening. Binary mass ratio approximated by radius ratio. Eccentric checks use local fits at e = 0.25. Residual rotations test circular shapes only. Margins are diagnostic and do not give planet probabilities.",
    )
