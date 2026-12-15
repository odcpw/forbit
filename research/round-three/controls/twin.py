"""Construct two different injector classes with identical flux in both apertures."""

import json

import numpy as np
import setuptools  # noqa: F401  # BATMAN 2.5.3 uses distutils

# isort: split
import batman

from audit import geometry, require


def scene(impact, kind):
    period, mass, radius = 4.0, 0.45, 0.45
    k = 6 * 0.0091577 / radius if kind == "planet" else 0.12210266666666666
    a = 4.2083 * period ** (2 / 3) * mass ** (1 / 3) / radius
    e = 0.5
    p = batman.TransitParams()
    p.per, p.t0, p.a, p.rp, p.ecc, p.w = period, 0.0, a, k, e, 90.0
    p.inc = float(np.degrees(np.arccos(impact * (1 + e) / (a * (1 - e**2)))))
    p.u, p.limb_dark = [0.38, 0.24], "quadratic"
    dt = 0.0204336
    t = np.arange(-1.0, 20.0, dt)
    exp = {"exp_time": dt, "supersample_factor": 9}
    data = 1 - batman.TransitModel(p, t, **exp).light_curve(p)
    if kind == "binary":
        p.fp = 0.35 * k * k
        p.t_secondary = batman.TransitModel(p, t).get_t_secondary(p)
        data += (
            1
            + p.fp
            - batman.TransitModel(p, t, transittype="secondary", **exp).light_curve(p)
        )
    shape = geometry(
        {
            "period": p.per,
            "mass": mass,
            "stellar_radius": radius,
            "radius_ratio": k,
            "omega": p.w,
            "ecc": e,
            "inc": p.inc,
        }
    )
    return shape, k, 1 - 0.85 * data


def example(impact):
    _, kp, a = scene(impact, "planet")
    shape, kb, b = scene(impact, "binary")
    require(0.12 <= kb <= 0.35 and kp == kb, "radius-ratio mismatch")
    delta = np.abs(a - b) * 1e6
    return {
        "b": impact,
        "k": kb,
        "lower_bound": 1.5 * impact,
        "exterior_contact": 1 + kb,
        "shape": shape,
        "samples": len(a),
        "mismatches": int(np.count_nonzero(a != b)),
        "largest_difference_ppm": round(float(delta.max()), 5),
        "main_dip_ppm": round(float(1 - a.min()) * 1e6, 5),
    }


if __name__ == "__main__":
    miss = example(0.90)
    full = example(0.20)
    require(
        miss["shape"] == "miss" and miss["mismatches"] == 0, "degeneracy not reproduced"
    )
    require(
        full["shape"] == "full" and full["mismatches"] > 0,
        "secondary missing from positive control",
    )
    print(json.dumps({"miss": miss, "full": full}, sort_keys=True, indent=2))
