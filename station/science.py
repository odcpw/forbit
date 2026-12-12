"""Kepler timings in BKJD. All timing fits use Kepler alone, never TESS windows."""

import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import median_filter
from scipy.signal import find_peaks


def mad(a):
    return 1.4826 * np.median(abs(a - np.median(a)))


def box(x, d):
    return np.clip(3 - 5 * abs(x) / d, 0, 1)


def subtract(a, planets):
    """Subtract empirical, training-only median depth profiles in known transit windows."""
    t, f, _, _, q = a
    out = a.copy()
    used = []
    for s in planets:
        d = s["hours"] / 24
        p = s["period"]
        if not 0 < d < 0.3 * p:
            continue
        phase = ((t - s["epoch"] + p / 2) % p - p / 2) / d
        use = abs(phase) < 0.75
        train = use & (q <= 11)
        # Avoid learning a template from a single event. Mask sparse events.
        if train.sum() < 35 or np.unique(np.rint((t[train] - s["epoch"]) / p)).size < 3:
            used.append(
                dict(
                    name=s["name"], model="excluded", points=int(use.sum()), depth=None
                )
            )
            out[1, use] = np.nan
            continue
        z = np.arange(-0.7, 0.71, 0.1)
        y = []
        for c in z:
            v = out[1, train & (abs(phase - c) < 0.08)]
            v = v[np.isfinite(v)]
            y.append(max(0, 1 - np.median(v)) if len(v) >= 3 else 0)
        pred = np.interp(phase[use], z, y, left=0, right=0)
        out[1, use] += pred
        used.append(
            dict(
                name=s["name"],
                model="median profile",
                points=int(use.sum()),
                depth=round(max(y) * 1e6, 2),
            )
        )
    return out[:, np.isfinite(out[1])], used


def timefit(a, s, *, uncertainty=None):
    # Fit a softened box and an epoch correction, keeping individual events
    # separate from the combined ephemeris. Quote formal errors as diagnostics.
    t, f = a[:2]
    p, e, d = s["period"], s["epoch"], s["hours"] / 24
    if not 0 < d < 0.3 * p:
        return None
    n = np.rint((t - e) / p)
    origin = int(np.median(n))
    phase = t - e - p * n
    use = abs(phase) < min(d * 1.75, p * 0.44)
    if use.sum() < 20:
        return None
    x, y, m = phase[use], 1 - f[use], n[use] - origin
    scale = max(1.0, np.ptp(m))
    scatter = max(1e-6, mad(y))

    def residual(v):
        shift, drift, depth, base = v
        return (y - depth * box(x - shift - drift * m / scale, d) - base) / scatter

    fit = least_squares(
        residual,
        [0.0, 0.0, 0.0002, 0.0],
        loss="soft_l1",
        bounds=([-0.5 * d, -1.25 * d, 0, -0.03], [0.5 * d, 1.25 * d, 0.25, 0.03]),
        max_nfev=45,
    )
    shift, drift, depth, _ = fit.x
    pe = float(p + drift / scale)
    ep = float(e + p * origin + shift)
    times = []
    for j in np.unique(m):
        lo, hi = np.searchsorted(t, ep + j * pe + np.array([-1.5, 1.5]) * d)
        tx = t[lo:hi] - ep - j * pe
        if (
            min((tx < -0.7 * d).sum(), (tx > 0.7 * d).sum(), (abs(tx) < 0.5 * d).sum())
            < 2
        ):
            continue
        yy = 1 - f[lo:hi]
        grid = np.linspace(-0.4 * d, 0.4 * d, 33)
        templates = box(tx[None, :] - grid[:, None], d)
        templates -= templates.mean(axis=1, keepdims=True)
        z = (
            (templates @ yy)
            / np.maximum(np.linalg.norm(templates, axis=1), 1e-12)
            / scatter
        )
        i = z.argmax()
        if z[i] >= 5 and 0 < i < len(z) - 1:
            times.append(
                [
                    round(float(ep + j * pe), 5),
                    round(float(grid[i] * 1440), 2),
                    round(float(z[i]), 2),
                ]
            )
    span = np.ptp(t)
    snr = float(
        depth * np.sqrt((box(x - shift - drift * m / scale, d) ** 2).sum()) / scatter
    )
    trusted = bool(
        fit.success and snr >= 6 and span / p >= 4 and not np.any(fit.active_mask)
    )
    err = None
    if trusted and np.linalg.matrix_rank(fit.jac) == 4:
        cov = np.linalg.pinv(fit.jac.T @ fit.jac)
        err = round(float(np.sqrt(max(cov[1, 1], 0)) / scale * 86400), 3)
        if uncertainty is not None:
            # Covariance for epoch and period in square days at the fitted pivot.
            uncertainty.update(
                epoch_var=float(cov[0, 0]),
                cross=float(cov[0, 1] / scale),
                period_var=float(cov[1, 1] / scale**2),
            )
    return dict(
        period=pe if trusted else p,
        epoch=ep if trusted else e,
        hours=s["hours"],
        name=s.get("name", "Kepler dip"),
        fit=trusted,
        period_error_s=err,
        depth_ppm=round(float(depth * 1e6), 2),
        snr=round(snr, 2),
        timings=times,
        scatter_min=round(float(mad(np.array(times)[:, 1])), 2)
        if len(times) > 2
        else None,
    )


def isolated(a, known=()):
    """Multi-scale negative boxes with symmetric shoulders. Retain aliases, never assign an orbit."""
    t, f, _, sap, q = a
    if len(t) < 150:
        return []
    cand = []
    for quarter in np.unique(q):
        ix = q == quarter
        x, y, s = t[ix], f[ix], sap[ix]
        if len(x) < 100:
            continue
        sig = max(mad(y), 1e-6)
        c = np.r_[0, np.cumsum(y - 1)]
        for width in (0.085, 0.15, 0.25, 0.4, 0.66, 0.9):
            L, A, B, C, D, R = np.searchsorted(
                x,
                x[None, :] + width * np.array([-2, -0.78, -0.5, 0.5, 0.78, 2])[:, None],
            )
            n = C - B
            nexp = width / 0.0204336
            valid = (
                (n >= max(0.75 * nexp, 4))
                & ((A - L) > 0.68 * nexp)
                & ((R - D) > 0.68 * nexp)
            )
            left = (c[A] - c[L]) / np.maximum(A - L, 1)
            right = (c[R] - c[D]) / np.maximum(R - D, 1)
            deficit = np.minimum(left, right) - (c[C] - c[B]) / np.maximum(n, 1)
            score = np.where(valid, deficit * np.sqrt(n) / sig / 1.23, 0)
            for j in find_peaks(score, height=8, distance=max(3, int(nexp)))[0]:
                if any(
                    abs(
                        (x[j] - v["epoch"] + v["period"] / 2) % v["period"]
                        - v["period"] / 2
                    )
                    < max(width, v["hours"] / 24)
                    for v in known
                ):
                    continue
                out = np.r_[y[L[j] : A[j]], y[D[j] : R[j]]]
                ins = y[B[j] : C[j]]
                baseline = np.median(out)
                if (ins < baseline).mean() < 0.85 or baseline - np.median(
                    ins
                ) < 0.62 * deficit[j]:
                    continue
                if np.max(np.diff(x[B[j] : C[j]])) > 2.1 * 0.0204336:
                    continue
                # Local noise and dip estimates must also survive dropping the deepest cadence.
                z = (
                    (baseline - np.mean(np.sort(ins)[1:]))
                    * np.sqrt(n[j] - 1)
                    / (max(sig, mad(out)) * 1.23)
                )
                if z < 7:
                    continue
                aperture = np.r_[s[L[j] : A[j]], s[D[j] : R[j]]]
                in_sap = s[B[j] : C[j]]
                sap_sign = (
                    bool(np.median(aperture) > np.median(in_sap))
                    if np.isfinite(aperture).all() and len(in_sap) and np.isfinite(in_sap).all()
                    else None
                )
                cand.append(
                    dict(
                        day=round(float(x[j]), 6),
                        quarter=int(quarter),
                        hours=round(width * 24, 3),
                        depth=round(float(deficit[j] * 1e6), 2),
                        snr=round(float(min(score[j], z)), 2),
                        aperture=sap_sign,
                    )
                )
    peaks = []
    for w in sorted(cand, key=lambda v: -v["snr"]):
        if all(abs(w["day"] - b["day"]) > 1.2 for b in peaks):
            peaks.append(w)
        if len(peaks) >= 16:
            break
    peaks.sort(key=lambda v: v["day"])
    return peaks


def links(a, events):
    # Enumerate P = delta / n and rule out aliases contradicted by clean coverage.
    t, f = a[:2]
    pairs = []
    for i, u in enumerate(events):
        for v in events[i + 1 :]:
            delta = v["day"] - u["day"]
            if delta < 60 or max(u["depth"], v["depth"]) > 2 * min(
                u["depth"], v["depth"]
            ):
                continue
            if max(u["hours"], v["hours"]) > 2 * min(u["hours"], v["hours"]):
                continue
            d = min(u["hours"], v["hours"]) / 24
            viable = []
            for n in range(1, int(delta / 60) + 1):
                p = delta / n
                misses = 0
                for j in range(
                    int(np.ceil((t[0] - u["day"]) / p)),
                    int(np.floor((t[-1] - u["day"]) / p)) + 1,
                ):
                    if j in (0, n):
                        continue
                    t0 = u["day"] + j * p
                    lo, hi = np.searchsorted(t, [t0 - 0.4 * d, t0 + 0.4 * d])
                    if (
                        hi - lo > 0.55 * d / 0.0204336
                        and 1 - np.median(f[lo:hi])
                        < 0.35 * min(u["depth"], v["depth"]) * 1e-6
                    ):
                        misses += 1
                if not misses:
                    viable.append(round(p, 6))
            if viable:
                pairs.append(dict(first=u["day"], second=v["day"], periods=viable))
    return pairs


def summarize(a, deep=False, known=()):
    t, f, _, _, q = a
    slices = []
    for v in np.unique(q):
        x = t[q == v]
        slices.append([int(v), round(float(x[0]), 4), round(float(x[-1]), 4), len(x)])
    if len(t) < 100:
        return dict(
            quarters=slices, noise=None, limit=None, events=[], pairs=[], span=0
        )
    # Empirical three-hour binned scatter, in ppm. A nominal five-event estimate only.
    g = np.floor(t / 0.125).astype(int)
    g -= g.min()
    count = np.bincount(g)
    good = count >= 5
    v = np.bincount(g, weights=f - 1)[good] / count[good]
    noise = round(float(mad(v) * 1e6), 2) if len(v) > 15 else None
    events = isolated(a, known) if deep else []
    return dict(
        quarters=slices,
        noise=noise,
        limit=round(7 * noise / np.sqrt(5), 1) if noise else None,
        span=round(float(np.ptp(t)), 2),
        events=events,
        pairs=links(a, events),
        long=deep,
    )


def describe(a, known, deep, solution):
    out = summarize(a, deep, known)
    timed = []
    for planet in known:
        fit = timefit(a, planet)
        if fit:
            timed.append(fit)
    out["known_timings"] = timed
    if solution and not solution["flags"]:
        out["timing"] = timefit(a, solution)
    # Conservatively identify rare events needing inspection, not confirmed orbits.
    usable = [
        e
        for e in out["events"]
        if e["aperture"] and e["snr"] >= 10 and e["depth"] < 30000
    ]
    if 0 < len(usable) <= 4:
        dates = {e["day"] for e in usable}
        if any({p["first"], p["second"]} <= dates for p in out["pairs"]):
            out["flag"] = "Possible pair"
        elif len(usable) == 1 and usable[0]["snr"] >= 12:
            out["flag"] = "Isolated dip"
        elif len(usable) >= 2 and max(e["snr"] for e in usable) >= 15:
            out["flag"] = "Irregular dips"
    return out


def refine_ephemeris(train, best):
    """Robust, continuous transit timing fit using early samples only.

    Period and phase corrections are in units of a transit duration. Estimate
    duration and ingress together to avoid quantizing timing to BLS bins.
    """
    t, f, err = train[:3]
    p, d, e = best["period"], best["duration"], best["epoch"]
    if best["snr"] < 9 or d >= 0.15 * p or np.ptp(t) < 4 * p:
        return None
    n = np.rint((t - e) / p)
    origin = round(float(np.median(n)))
    span = max(1, np.ptp(n))
    phase = (t - e - p * n) / d
    ok = abs(phase) < min(1.75, 0.46 * p / d)
    if np.sum(ok) < 40 or np.unique(n[ok]).size < 5:
        return None
    x, y, w, m = phase[ok], (1 - f[ok]) * 1e6, err[ok] * 1e6, (n[ok] - origin) / span
    base = np.median(y[abs(x) > 0.8])
    depth = np.median(y[abs(x) < 0.35]) - base
    if not np.isfinite(depth) or depth <= 0:
        return None

    def residual(v):
        offset, drift, width, ramp, amp, dc = v
        # Integrate the piecewise-linear profile over a long cadence.
        half = 0.0204336 / (2 * d)
        t0 = x - offset - drift * m

        def primitive(t):
            z = abs(t) - width * 0.5 + ramp * 0.5
            v = np.clip(z, 0, ramp)
            return np.sign(t) * (abs(t) - v * (z - 0.5 * v) / ramp)

        profile = (primitive(t0 + half) - primitive(t0 - half)) / (2 * half)
        return (y - amp * profile - dc) / w

    fit = least_squares(
        residual,
        [0.0, 0.0, 1.0, 0.21, depth, base],
        loss="soft_l1",
        bounds=(
            [-0.42, -0.80, 0.6, 0.06, 0, -np.inf],
            [0.42, 0.80, 1.65, 0.55, np.inf, np.inf],
        ),
        x_scale="jac",
        max_nfev=38,
    )
    if not fit.success or np.any(fit.active_mask[:3]) or not np.isfinite(fit.x).all():
        return None
    shift, drift, width, ramp, amp, dc = fit.x
    period = float(p + d * drift / span)
    epoch = float(e + p * origin + shift * d)
    # A refit outside the local period search is a different hypothesis.
    # Keep the original period in this case. Do not choose by later S/N.
    if (
        abs(period / p - 1) > 0.00005
        or not 0.7 <= period <= 60
        or not 0.02 <= width * d < 0.15 * period
    ):
        return None
    return dict(
        period=period,
        epoch=epoch,
        duration=float(d * width),
        ingress=float(d * ramp),
        depth_ppm=round(float(amp), 3),
    )
