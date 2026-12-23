"""Out-of-object chronological prediction of real MPC positions. No orbital elements."""

import sys, json
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sample import cohort, c
from holdout import visits
from forecast import direction, axes, projected, orbit


def data(prior, folder, *, start=160):
    selected = []
    for name in cohort(prior, start=start):
        p = folder / ("mpc-" + name + ".json")
        if not p.exists():
            raise ValueError("missing observation file")
        raw = p.read_bytes()
        records = json.loads(raw)[0]["ADES_DF"]
        if not all(str(r["permid"]) == name for r in records):
            raise ValueError("identity")
        nights = visits(records, Counter())
        # First available position on each UTC date. Eligibility from dates alone.
        for day in sorted(nights):
            days = sorted(k for k in nights if 180 <= day - k <= 1280)
            if len(days) < 12 or days[-1] - days[0] < 550 or day - days[-1] > 550:
                continue
            selected.append(
                (c.digest(raw), [nights[k][0] for k in days], nights[day][0])
            )
            break
    return selected


def directions(s, dt, obs, gravity):
    # 1/parallax is a reference length. Initial position and velocity use
    # barycentric tangent axes and years. Account for differential light time.
    a, b, dx, dy, dz, inv = s
    r = np.array([1.0, a, b]) / inv
    v = np.array([dx, dy, dz]) / (365.25 * inv)
    tau = dt
    for _ in range(3):
        at = orbit.integrate(r, v, tau, truth=True) if gravity else r + tau * v
        rel = at - obs
        tau = (
            dt
            - (np.linalg.norm(rel, axis=-1, keepdims=True) - np.linalg.norm(r))
            / orbit.C
        )
    return rel[:, 1:] / rel[:, 0, None]


def forecast(anchor, when):
    basis = axes(anchor)
    xy = projected(direction([r[1:] for r in anchor]), basis) / orbit.ARC
    t = Time([a[0] for a in anchor] + [when], format="mjd", scale="utc").tdb
    dt = (t.jd - t[:-1].mean().jd)[:, None]
    obs = (
        orbit.observer(t)
        + get_body_barycentric("sun", t, ephemeris="builtin").xyz.to_value("au").T
    ) @ basis.T
    # Solve both gnomonic projection equations for the same six unknowns.
    rhs = xy.ravel()
    A = np.zeros((len(xy), 2, 6))
    A[:, :, :2] = np.eye(2)
    A[:, :, 2] = -xy * dt[:-1] / 365.25
    A[:, :, 3:5] = np.eye(2) * dt[:-1, None] / 365.25
    A[:, :, 5] = xy * obs[:-1, :1] - obs[:-1, 1:]
    s = np.linalg.lstsq(A.reshape(-1, 6), rhs, rcond=None)[0]
    s[-1] = np.clip(s[-1], 1 / 125, 1 / 18)
    outputs = []
    for gravity in [False, True]:

        def residual(v):
            return (
                (directions(v, dt[:-1], obs[:-1], gravity) - xy) * orbit.ARC
            ).ravel()

        fit = least_squares(
            residual,
            s,
            bounds=([-np.inf] * 5 + [1 / 150], [np.inf] * 5 + [1 / 15]),
            loss="soft_l1",
            f_scale=0.3,
            max_nfev=90,
        )
        if not fit.success or not np.isfinite(fit.x).all():
            outputs.append(None)
            continue
        s = fit.x
        if gravity:
            r = np.linalg.norm(np.r_[1.0, s[:2]]) / s[-1]
            speed2 = np.sum(s[2:5] ** 2) / (365.25 * s[-1]) ** 2
            if speed2 >= 2 * orbit.MU / r:
                outputs.append(None)
                continue
        pred = directions(s, dt[-1:], obs[-1:], gravity)[0]
        outputs.append(orbit.unit(np.r_[1.0, pred] @ basis).tolist())
    return outputs


def score(rows):
    details = []
    for i in [0, 1]:
        vals = [r["error"][i] for r in rows if r["error"][i] is not None]
        details.append(
            dict(
                hit=sum(v <= 30 for v in vals),
                median_arcsec=round(float(np.median(vals)), 3) if vals else None,
                missed_fit=len(rows) - len(vals),
            )
        )
    return dict(n=len(rows), rectilinear=details[0], gravity=details[1], promoted=False)


def main():
    action = sys.argv[1]
    if action == "recount":
        doc = json.loads(Path(__file__).with_name("arcs.json").read_bytes())
        print(score(doc["rows"]))
        return
    prior, folder = map(Path, sys.argv[2:4])
    dest = folder / "complete-predictions.json"
    cases = data(prior, folder)
    if action == "predict":
        out = [(key, forecast(anchor, test[0])) for key, anchor, test in cases]
        c.save(dest, json.dumps(out, sort_keys=True, allow_nan=False).encode())
        print(len(cases), c.digest(dest.read_bytes()))
        return
    raw = dest.read_bytes()
    if c.digest(raw) != action:
        raise ValueError("lock")
    rows = []
    for (key, anchor, test), (h, outputs) in zip(cases, json.loads(raw), strict=True):
        if h != key or len(outputs) != 2:
            raise ValueError("object")
        target = direction([test[1:]])[0]
        errors = [
            None
            if q is None
            else round(
                float(2 * orbit.ARC * np.arcsin(np.linalg.norm(target - q) / 2)), 6
            )
            for q in outputs
        ]
        rows.append(
            dict(
                nights=len(anchor), gap=round(test[0] - anchor[-1][0], 1), error=errors
            )
        )
    print(json.dumps(dict(rows=rows, result=score(rows)), allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
