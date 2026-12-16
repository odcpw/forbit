"""Replay possible occultations on spent controls. Original FITS files stay private."""

import json
import sys
from hashlib import sha256
from pathlib import Path

import batman
import numpy as np
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "research/round-three/controls"))
from audit import geometry, phase_check

from collect import cohort

for path, h in {
    "station/calibrate.py": "5764a19fa335ad70309045646d3582c4d3eef9591a738011777daf53123aff5e",
    "engine/transit.py": "c2870982db0f2f067d0babbb764b8aa308cc5d257092f91a5c20125e4dcce82d",
    "station/vetting.py": "7ca44a5a09a11af231b6b87e2381be13cf723aa31a67480135242e32f9166be8",
}.items():
    source = ROOT / path
    if sha256(source.read_bytes()).hexdigest() != h:
        raise ValueError("changed CPU or vetting code")
    sys.path.insert(0, str(source.parent))
import transit
import vetting


def shape(params, t):
    return (
        1
        + params.fp
        - batman.TransitModel(
            params, t, transittype="secondary", exp_time=0.0204336, supersample_factor=9
        ).light_curve(params)
    )


def restore(data, params):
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
    valid = np.isfinite(t)
    t = np.ascontiguousarray(t[valid])
    main = 1 - batman.TransitModel(
        p, t, exp_time=0.0204336, supersample_factor=9
    ).light_curve(p)
    p.fp = 0.35 * p.rp**2
    p.t_secondary = batman.TransitModel(p, t).get_t_secondary(p)
    other = shape(p, t)
    complete = data.copy()
    first = data.copy()
    scale = params["dilution"]
    if abs((main + other).max() * scale * 1e6 - params["peak_ppm"]) > 1e-6:
        raise ValueError("peak mismatch")
    for col in ("PSF_FLAT_FLUX", "SAP_FLUX"):
        complete[col][valid] *= 1 - scale * (main + other)
        first[col][valid] *= 1 - scale * main
    return complete, first, p


def fwhm(p):
    # One entire orbit centred on nominal superior conjunction, <= 1 minute bins.
    n = int(np.ceil(1440 * p.per))
    grid = p.t_secondary + p.per * ((np.arange(n) + 0.5) / n - 0.5)
    y = shape(p, grid)
    if not y.max() > 1e-12:
        raise ValueError("unresolved shape")
    idx = np.flatnonzero(y >= 0.5 * y.max())
    if len(idx) != idx[-1] - idx[0] + 1 or idx[0] == 0 or idx[-1] == n - 1:
        raise ValueError("ambiguous half maximum")
    return len(idx) * p.per / n


def fit(data, period, v):
    t, f, dy, _, q = transit.series(data, "observed")
    early = q <= 11
    scan = BoxLeastSquares(t[early], f[early], dy[early]).power(
        [period],
        [0.05, 0.065, 0.08, 0.095, 0.11, 0.13, 0.16, 0.19, 0.22],
        oversample=10,
    )
    duration, epoch = float(scan.duration[0]), float(scan.transit_time[0])
    repeat = vetting.assess(data, period, 24 * duration, epoch)
    if any(
        v[key] != repeat[key] for key in ("apertures", "secondary", "state", "blockers")
    ):
        raise ValueError("archived vetting mismatch")
    return duration, epoch


def measure(case, root):
    k, n, h, v = case["locator"]
    file = root / (h + ".fits")
    if file.stat().st_size != n or sha256(file.read_bytes()).hexdigest() != h:
        raise ValueError("curve integrity")
    with fits.open(file, memmap=False) as hd:
        if hd[0].header["KEPLERID"] != k or hd[1].name != "LIGHTCURVE_STITCHED":
            raise ValueError("wrong curve")
        obs = np.asarray(hd[1].data).copy()
    full, primary, p = restore(obs, case["params"])
    period = case["fit"]
    duration, epoch = fit(full, period, v)
    sec = v["secondary"]
    w = sec["hours"] / 24
    windows = [
        (period, epoch + sec["phase"] * period, w),
        (p.per, p.t_secondary, w),
        (p.per, p.t_secondary, fwhm(p)),
    ]

    def diagnostics(data):
        samples = vetting.samples(data)
        outside = (
            abs((samples[0] - epoch + 0.5 * period) % period - 0.5 * period)
            > 1.25 * duration
        )
        early = samples[4] <= 11
        arrays = [samples[:, outside & train] for train in (early, ~early)]
        counts = [
            int(np.sum(shape(p, np.ascontiguousarray(a[0])) > 1e-12))
            for a in (samples[:, early], samples[:, ~early], *arrays)
        ]
        checks = []
        for i, (per, t0, width) in enumerate(windows):
            results = []
            for a, key in zip(arrays, ("early", "late"), strict=True):
                d = vetting.depths(a, per, width, t0, False)
                if data is full and not i and d != sec[key]:
                    raise ValueError("box mismatch")
                results.append(None if d is None else d["snr"])
            checks.append(results)
        return counts, checks

    counts, original = diagnostics(full)
    background = diagnostics(primary)[1]
    return [
        geometry(case["params"]),
        phase_check(case["params"], sec),
        counts,
        original,
        background,
    ]


def run(root):
    cases = cohort(root)
    data = []
    for i, case in enumerate(cases, 1):
        values = measure(case, root)
        data.append(values)
        if i % 10 == 0:
            print("verified", i, file=sys.stderr)
    return {
        "bytes": sum(c["locator"][1] for c in cases),
        "outcomes": sorted(data, key=json.dumps),
    }


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), allow_nan=False, separators=(",", ":")))
