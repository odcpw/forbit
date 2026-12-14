"""Experimental search for repeated positive events. Never adjusts a model on later quarters."""

import numpy as np
from astropy.timeseries import BoxLeastSquares, LombScargle
import transit

SPLIT = transit.PARAMS["last_training_quarter"]
BANDS = ((0.7, 60), (60, 300))


def series(table):
    """Keep multi-cadence positive excursions. Limit isolated spikes before proposing periods."""
    parts = []
    for q in np.unique(table["QUARTER"]):
        d = table[table["QUARTER"] == q]
        t, f, e, s = (
            d[c].astype(float)
            for c in ("TIME", "PSF_FLAT_FLUX", "PSF_FLAT_FLUX_ERR", "SAP_FLUX")
        )
        ok = (
            (d["SAP_QUALITY"] == 0)
            & (d["FLATTEN_MASK"] == 0)
            & np.isfinite(t + f + e)
            & (f > 0)
            & (e > 0)
        )
        if ok.sum() < 100:
            continue
        ok &= e < 5 * np.median(e[ok])
        if ok.sum() < 100:
            continue
        order = np.argsort(t[ok])
        t, f, e, s = [a[ok][order] for a in (t, f, e, s)]
        y = f / np.median(f) - 1
        scatter = transit.mad(y)
        if not 0 < scatter <= 0.1:
            continue
        adjacent = (np.diff(t) < 0.035) & (np.diff(t) > 0)
        support = (
            np.r_[False, adjacent & (y[:-1] > 2 * scatter)]
            | np.r_[adjacent & (y[1:] > 2 * scatter), False]
        )
        # Saturate the influence of any one cadence, including deep eclipses.
        y = np.clip(y, -6 * scatter, np.where(support, 30, 6) * scatter)
        error = np.maximum(e / np.median(e), 0.5) * scatter
        parts.append(np.array([t, y, error, s, np.full(len(t), q)]))
    if not parts:
        return np.empty((5, 0))
    a = np.hstack(parts)
    return a[:, a[0].argsort()]


def residuals(a):
    """Early-only harmonic nuisance fit with Huber weights. Extrapolate without refitting."""
    t, y, e, _, q = a
    train = q <= SPLIT
    modes = []
    r = y.copy()
    for _ in range(2):
        if not np.ptp(r[train]):
            break
        pilot = np.clip(r[train] / e[train], -3, 3)
        freq, power = LombScargle(t[train], pilot).autopower(
            minimum_frequency=0.02, maximum_frequency=5, samples_per_peak=6
        )
        j = np.argmax(power)
        if not power[j] > 0.01:
            break
        modes.append(float(freq[j]))
        phase = t[:, None] * (2 * np.pi * np.outer(modes, [1, 2]).ravel())
        X = np.column_stack([np.ones(len(t)), np.sin(phase), np.cos(phase)])
        u = X[train] / e[train, None]
        v = y[train] / e[train]
        weight = np.ones(len(v))
        for _ in range(4):
            beta = np.linalg.lstsq(u * weight[:, None], v * weight, rcond=None)[0]
            weight = np.sqrt(np.minimum(1, 1.5 / np.maximum(abs(v - u @ beta), 1e-9)))
        r = y - X @ beta
    result = a.copy()
    result[1] = r
    # Scale by a robust residual dispersion for each quarter, preserving relative weights.
    for quarter in np.unique(q):
        mask = q == quarter
        result[2, mask] *= max(0.1, transit.mad(r[mask] / e[mask]))
    return result, modes


def events(a, period, epoch, width, shape):
    """Weighted pulse contrasts after projecting out an affine baseline in each window."""
    t, y, e, s, q = a
    cycle = np.rint((t - epoch) / period)
    u = (t - epoch - cycle * period) / width
    use = abs(u) < min(2.5, 0.48 * period / width)
    _, idx = np.unique(cycle[use], return_inverse=True)
    u, y, e, s, q = [v[use] for v in (u, y, e, s, q)]

    def total(v):
        return np.bincount(idx, weights=v)

    inside = abs(u) < 0.5
    good = (total(inside) >= 3) & (total(u < -0.85) >= 2) & (total(u > 0.85) >= 2)
    n = total(np.ones_like(u))
    good &= total(q * q) * n == total(q) ** 2
    if not good.any():
        return None
    # Residualize the template against constant and time (weighted partial regression).
    w = 1 / e**2
    kernel = inside.astype(float) if shape == "box" else np.exp(-4 * np.log(2) * u**2)
    x = u - (total(w * u) / total(w))[idx]
    h = kernel - (total(w * kernel) / total(w))[idx]
    slope = total(w * h * x) / np.maximum(total(w * x * x), 1e-24)
    h -= slope[idx] * x
    info = total(w * h * h)
    good &= info > 1e-12
    if not good.any():
        return None
    amps = total(w * h * y)[good] / info[good]
    sap = total(w * h * s)[good]
    quarters = (total(q)[good] / n[good]).astype(int)
    agree = (amps > 0) & np.isfinite(sap) & (sap > 0)
    var = 1 / info[good]

    def estimate(keep):
        m = amps[keep]
        uncertainty = np.sqrt(
            max(var[keep].mean(), m.var(ddof=1) if len(m) > 1 else 0) / len(m)
        )
        return float(m.mean() / uncertainty), float(m.mean()), float(uncertainty)

    keep = np.ones(len(amps), dtype=bool)
    z, amplitude, error = estimate(keep)
    keep[np.argmax(amps)] = False
    trimmed = estimate(keep)[0] if keep.any() else 0.0
    return dict(
        n=len(amps),
        snr=z,
        amplitude=amplitude,
        error=error,
        trimmed=trimmed,
        support=int(agree.sum()),
        quarters=len(np.unique(quarters[agree])),
    )


def supported(stats, early):
    return bool(
        stats
        and stats["n"] >= (3 if early else 2)
        and stats["snr"] >= (6 if early else 5)
        and stats["quarters"] >= 2
        and stats["support"] >= 0.65 * stats["n"]
        and (stats["n"] < 3 or stats["trimmed"] >= 3)
    )


def propose(train, lower, upper):
    import gpu

    inverted = train.copy()
    inverted[1] = 1 - train[1]
    peaks, _, _ = gpu.survey(inverted, lower, upper)
    grid = np.asarray(peaks)[:, None] * np.linspace(0.99995, 1.00005, 51)
    periods = grid.clip(lower, upper).ravel()
    durations = (
        [0.1, 0.15, 0.2, 0.29, 0.44, 0.6]
        if lower >= 60
        else [0.05, 0.08, 0.11, 0.15, 0.21, 0.29]
    )
    fit = BoxLeastSquares(*inverted[:3]).power(periods, durations, oversample=8)
    best = None
    for start in range(0, len(periods), grid.shape[1]):
        j = start + int(np.argmax(fit.power[start : start + grid.shape[1]]))
        p, d, t, z = [
            float(v[j])
            for v in (fit.period, fit.duration, fit.transit_time, fit.depth_snr)
        ]
        if not np.isfinite([p, d, t, z]).all() or z < 10 or d / p > 0.09 or d <= 0.05:
            continue
        for shape in ("box", "gaussian"):
            stats = events(train, p, t, d, shape)
            if not supported(stats, True):
                continue
            if best is None or stats["trimmed"] > best["early"]["trimmed"]:
                best = dict(period=p, epoch=t, width=d, shape=shape, early=stats)
    return best


def search(a):
    a, modes = residuals(a)
    train = a[4] <= SPLIT
    proposals = [propose(a[:, train], *band) for band in BANDS]
    # A long-period proposal can simply select every nth short-period event.
    # Compare predicted centres at both ends of training, before opening the holdout.
    short, long = proposals
    if short and long:
        p = short["period"]
        multiple = round(long["period"] / p)
        cycles = np.rint((a[0, train][[0, -1]] - long["epoch"]) / long["period"])
        offset = (long["epoch"] - short["epoch"] + p / 2) % p - p / 2
        drift = offset + cycles * (long["period"] - multiple * p)
        if max(abs(drift)) <= max(short["width"], long["width"]) / 2:
            weaker = 1 if short["early"]["trimmed"] >= long["early"]["trimmed"] else 0
            proposals[weaker] = None
    # At most one locked ephemeris and shape per band gets to see the future.
    for p in proposals:
        if not p:
            continue
        later = events(a[:, ~train], p["period"], p["epoch"], p["width"], p["shape"])
        early = p["early"]
        p["later"] = later
        p["passed"] = bool(
            supported(later, False)
            and abs(early["amplitude"] - later["amplitude"])
            <= 4 * np.hypot(early["error"], later["error"])
        )
    return dict(modes=modes, proposals=proposals)
