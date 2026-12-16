"""Ask what the existing secondary diagnostic would say at a recorded extended fit."""

import json
import sys
from hashlib import sha256
from pathlib import Path

import batman
import numpy as np
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "controls"))
from curves import sample
from replay import geometry, restore, transit, vetting


def planet(data, params):
    p = batman.TransitParams()
    p.t0 = params["epoch"]
    p.per = params["period"]
    p.a = (
        4.2083 * p.per ** (2 / 3) * params["mass"] ** (1 / 3) / params["stellar_radius"]
    )
    p.rp = params["radius_ratio"]
    p.inc = params["inc"]
    p.ecc = params["ecc"]
    p.w = params["omega"]
    p.u = [0.38, 0.24]
    p.limb_dark = "quadratic"
    t = data["TIME"].astype(float)
    ok = np.isfinite(t)
    profile = 1 - batman.TransitModel(
        p, np.ascontiguousarray(t[ok]), exp_time=0.0204336, supersample_factor=9
    ).light_curve(p)
    change = profile * params["dilution"]
    if abs(change.max() * 1e6 - params["peak_ppm"]) > 1e-6:
        raise ValueError("peak mismatch")
    for name in ("PSF_FLAT_FLUX", "SAP_FLUX"):
        data[name][ok] *= 1 - change
    return data


def same(expected, actual):
    if expected.keys() != actual.keys():
        return False
    for k, a in actual.items():
        b = expected[k]
        if k in ("n", "positive") or a is None or b is None:
            if a != b:
                return False
        elif not abs(a - b) <= 0.01:
            return False
    return True


def refit(data, ext):
    p = ext["period"]
    series = transit.series(data, "observed")
    early = series[4] <= 11
    train = series[:, early]
    b = BoxLeastSquares(*train[:3]).power(
        [p], [0.1, 0.15, 0.2, 0.29, 0.44, 0.6], oversample=8
    )
    d, e = float(b.duration[0]), float(b.transit_time[0])
    a = transit.estimate(transit.events(train, p, d, e))
    rows = transit.events(series[:, ~early], p, d, e)
    z = transit.estimate(rows)
    if len(rows) == 1:
        v = rows[0]
        z.update(
            depth=v["depth_ppm"],
            error=v["error_ppm"],
            snr=round(v["depth_ppm"] / v["error_ppm"], 3),
        )
    if not same(ext["training"], a) or not same(ext["holdout"], z):
        return None
    return p, d * 24, e


def flags(report):
    s = report["secondary"]
    a = report["apertures"]

    def held(obj, field, limit):
        return bool(
            obj.get("early")
            and obj.get("late")
            and obj["early"][field] >= limit
            and obj["late"][field] >= 3
        )

    return held(s, "snr", 6), held(a, "excess_snr", 5)


def measure(root, case):
    k, n, h, _ = case["locator"]
    branch = case["kind"]
    par = case["params"]
    out = {
        "class": branch,
        "late_events": case["ext"]["holdout"]["n"],
        "geometry": geometry(par) if branch == "binary" else "planet",
    }
    path = root / (h + ".fits")
    if not path.exists():
        return {**out, "state": "missing"}
    if path.stat().st_size != n or sha256(path.read_bytes()).hexdigest() != h:
        raise ValueError("wrong curve")
    with fits.open(path, memmap=False) as hd:
        if hd[0].header["KEPLERID"] != k or hd[1].name != "LIGHTCURVE_STITCHED":
            raise ValueError("identity failed")
        obs = np.asarray(hd[1].data).copy()
    if branch == "binary":
        data, twin, _ = restore(obs, par)
    else:
        data = planet(obs, par)
    fit = refit(data, case["ext"])
    if fit is None:
        return {**out, "state": "disagreement"}
    r = vetting.assess(data, *fit)
    sec, wide = flags(r)
    if (sec or wide) != (r["state"] == "flagged"):
        raise ValueError("flag accounting")
    out.update(state=r["state"], secondary=sec, aperture=wide)
    if branch == "binary" and sec:
        out["twin_flag"] = flags(vetting.assess(twin, *fit))[0]
    return out


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    print(
        json.dumps(
            [measure(folder, c) for c in sample(folder)], sort_keys=True, indent=2
        )
    )
