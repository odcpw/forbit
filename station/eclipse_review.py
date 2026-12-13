"""Research-only eclipse checks on a locked ephemeris. No search or queue hooks."""

import numpy as np
from astropy.timeseries import LombScargle
from vetting import secondary_phase
from benchmark.process_noise import Noise


def subcycles(curve, period):
    """Explore integer multiples of frequency without changing any veto.

    Pick on early flux only. A non-sinusoidal signal itself produces
    harmonics, so a strong component alone cannot determine the true period.
    """
    early = curve[4] <= 11
    t, y = curve[:2, early]
    f = np.arange(2, 11) / period
    power = LombScargle(t, y).power(f, method="cython")
    if not np.isfinite(power).all():
        return None
    j = int(power.argmax())
    late = LombScargle(*curve[:2, ~early]).power(f[j])
    if not np.isfinite(late):
        return None
    return dict(
        multiple=j + 2, days=float(1 / f[j]), early=float(power[j]), late=float(late)
    )


def joint(curve, p, e, d):
    """Fit both primary parities and the circular secondary with correlated noise."""
    gp = Noise(curve)
    t = curve[0]
    n = np.rint((t - e) / p)

    def exposure(dt):
        return np.clip(0.5 + (d / 2 - abs(dt)) / 0.0204336, 0, 1)

    primary = exposure(t - e - n * p)
    secondary = exposure((t - e) % p - p / 2)
    design = np.column_stack(
        (primary * (n % 2 == 0), primary * (n % 2 == 1), secondary)
    )
    gram = design.T @ gp.project(design)
    if np.linalg.cond(gram) > 1e6:
        return None
    cov = np.linalg.inv(gram)
    fit = cov @ (design.T @ gp.datum)

    def strength(v):
        return round(float((v @ fit) / np.sqrt(v @ cov @ v)), 2)

    return dict(half=strength([0, 0, 1]), alternating=strength([1, -1, 0]))


def depths(curve, period, epoch, width):
    """One local contrast per cycle. Interpolate the continuum across the dip."""
    t, y, _, _, q = curve
    cycle = np.rint((t - epoch) / period)
    x = (t - epoch - cycle * period) / width
    use = (abs(x) < 1.8) & (abs(x) * width < 0.46 * period)
    x, y, cycle, q = (v[use] for v in (x, y, cycle, q))
    # Do not pool a step in the flux across a spacecraft roll.
    ids, group = np.unique(np.stack([cycle, q], axis=1), axis=0, return_inverse=True)

    def mean(mask):
        n = np.bincount(group[mask], minlength=len(ids))

        def avg(v):
            return np.bincount(
                group[mask], weights=v[mask], minlength=len(ids)
            ) / np.maximum(n, 1)

        return n, avg(x), avg(y)

    n, x0, y0 = mean(abs(x) < 0.45)
    l, x1, y1 = mean(x < -0.9)
    r, x2, y2 = mean(x > 0.9)
    ok = (n >= 2) & (l >= 2) & (r >= 2)
    slope = (y2[ok] - y1[ok]) / (x2[ok] - x1[ok])
    return ids[ok, 0], 1e6 * (y1[ok] + slope * (x0[ok] - x1[ok]) - y0[ok])


def contrast(values):
    if len(values) < 5:
        return None
    center = np.median(values)
    scatter = 1.4826 * np.median(abs(values - center))
    if not np.isfinite(scatter) or scatter <= 0:
        return None
    return dict(
        n=len(values),
        ppm=round(float(center), 2),
        # Diagnostic scale only. Correlated eclipses invalidate a Gaussian p-value.
        scale=round(float(1.2533 * scatter / np.sqrt(len(values))), 4),
    )


def check(curve, fit):
    """Choose an eccentric secondary on early data only. Recheck the identical phase."""
    p, e, d = fit["period"], fit["epoch"], fit["hours"] / 24
    if not np.isfinite([p, e, d]).all() or not 0 < d < 0.15 * p or p / d > 10000:
        return dict(state="unsupported")
    early = curve[4] <= 11
    outside = abs((curve[0] - e + 0.5 * p) % p - 0.5 * p) > 1.25 * d
    # vetting expects noise in row 3, while series provides aperture flux there.
    selection = curve[:, early & outside].copy()
    selection[3] = selection[2]
    proposal = secondary_phase(selection, p, d, e)
    trials = {"half": (0.5, d)}
    if proposal:
        trials["free"] = proposal
    tests = {}
    flags = []
    for name, (phase, width) in trials.items():
        pair = [
            contrast(depths(curve[:, subset & outside], p, e + phase * p, width)[1])
            for subset in (early, ~early)
        ]
        tests[name] = dict(phase=phase, hours=24 * width, windows=pair)
        if all(pair) and all(
            v["scale"] > 0 and v["ppm"] >= z * v["scale"]
            for v, z in zip(pair, (4 if name == "half" else 6, 3))
        ):
            flags.append(name)
    parity = []
    for subset in (early, ~early):
        cycle, y = depths(curve[:, subset], p, e, d)
        # Pair adjacent orbits to reduce sensitivity to slow changes in depth.
        even = {i: v for i, v in zip(cycle, y) if i % 2 == 0}
        parity.append(
            contrast(
                np.array([even[i - 1] - v for i, v in zip(cycle, y) if i - 1 in even])
            )
        )
    if (
        all(parity)
        and parity[0]["ppm"] * parity[1]["ppm"] > 0
        and all(
            v["scale"] > 0 and abs(v["ppm"]) >= z * v["scale"]
            for v, z in zip(parity, (4, 3))
        )
    ):
        flags.append("alternating")
    complete = (
        len(trials) == 2
        and all(parity)
        and all(all(test["windows"]) for test in tests.values())
    )
    try:
        gls = [joint(curve[:, s], p, e, d) for s in (early, ~early)]
    except (ValueError, np.linalg.LinAlgError):
        gls = [None, None]
    if all(gls):
        # Require agreement in sign with both local measurements. These are
        # model-dependent contrasts, never discovery significances.
        for name, local in (
            ("half", tests["half"]["windows"]),
            ("alternating", parity),
        ):
            if not all(local):
                continue
            sign = 1 if name == "half" else np.sign(gls[0][name])
            if all(
                sign * g[name] >= z and sign * v["ppm"] > 0
                for g, v, z in zip(gls, local, (6, 4))
            ):
                flags.append("joint_" + name)
    else:
        complete = False
    return dict(
        state="flagged" if flags else "unflagged" if complete else "incomplete",
        flags=flags,
        secondary=tests,
        alternating=parity,
        joint=gls,
    )
