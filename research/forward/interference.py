"""Post-test phase check for the published contaminant near HAT-P-37."""

from pathlib import Path
import json
import sys
import numpy as np
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import transits as tr


def audit(folder):
    roster = tr.load(HERE / "roster.json")["targets"]
    timing = tr.load(HERE / "timing.json")
    early = tr.load(HERE / "forecasts.json")
    (i,) = [j for j, r in enumerate(roster) if r["planet"] == "HAT-P-37 b"]
    r = roster[i]
    held = timing["rows"][i]
    tr.require(held["tic"] == r["tic"] and len(held["measured"]) >= 2, "reference")
    observed = np.array([v["btjd"] for v in held["measured"]])
    out = []
    reduced = []
    for j, (s, name) in enumerate(zip(r["sectors"], r["products"], strict=True)):
        path = folder / "fits" / name
        tr.require(
            tr.digest(path) == (early if j < 2 else timing)["inputs"][name],
            "curve changed",
        )
        t, y, e = tr.native_flux(path, s, r["tic"])
        ls = LombScargle(t, y, dy=e)

        def scan(low, high):
            frequency = np.linspace(low, high, 10001)
            powers = ls.power(frequency, method="fast", assume_regular_frequency=True)
            peak = frequency[powers.argmax()]
            step = (high - low) / 10000
            result = minimize_scalar(
                lambda f: -float(ls.power(f, method="cython")),
                bounds=(max(low, peak - step), min(high, peak + step)),
                method="bounded",
                options=dict(xatol=1e-10),
            )
            tr.require(result.success, "peak fit")
            return dict(days=1 / result.x, power=-result.fun)

        narrow = scan(2 / 0.49, 2 / 0.45)
        broad = scan(0.2, 11.0)
        # Post-hoc stress test. Fit both odd and even terms of a
        # possible binary at twice the photometric period. No claim
        # of source localization or recovery of a planetary transit.
        remove = LombScargle(t, y, dy=e, nterms=6).model(t, 0.5 / broad["days"])
        reduced.append((t, y - remove, e))
        after = tr.measurements(reduced[-1], r)
        out.append(
            dict(
                sector=s,
                narrow=narrow,
                broad=broad,
                before=len(tr.measurements((t, y, e), r)),
                after=len(after),
                residual_scatter=float(np.std(y - remove) / np.std(y)),
            )
        )

    def residuals(observed, p):
        cycles = np.rint((observed - observed[0]) / p)
        errors = (observed - observed[0] - cycles * p) * tr.DAY
        return dict(
            cycles=cycles.astype(int).tolist(), range_minutes=float(np.ptp(errors))
        )

    revised = np.array([v[0] for v in tr.measurements(reduced[2], r)])
    line = tr.linear_fit(*reduced[:2], r)
    residuals_new = (
        [tr.distance(line, v, line["epoch"], r["period"])[1] for v in revised]
        if line
        else []
    )
    return dict(
        sectors=out,
        sector82_vs_historical_planet=residuals(observed, r["period"]),
        after_vs_historical_planet=residuals(revised, r["period"])
        if len(revised)
        else None,
        after_exploratory_minutes=residuals_new,
        diagnostic_only=True,
    )


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1])), indent=2, allow_nan=False))
