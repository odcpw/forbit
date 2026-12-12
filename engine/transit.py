"""Blind short-period screen and prospective timing check on disjoint quarters."""

import csv
from functools import lru_cache

import numpy as np
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares

PARAMS = {
    "min_days": 0.7,
    "max_days": 25.0,
    "grid": 80000,
    "durations": [0.06, 0.09, 0.13, 0.17, 0.22],
    "last_training_quarter": 11,
    "search_snr": 9,
    "hold_snr": 5,
    "min_events": 5,
    "max_duty": 0.15,
}
PUBLIC = {5689121: "Bond / Mehta", 6691030: "Bond"}


def mad(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


def series(data, mode):
    parts = []
    for q in np.unique(data["QUARTER"]):
        d = data[data["QUARTER"] == q]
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
        t, f, e, s = [a[ok] for a in (t, f, e, s)]
        base = np.median(f)
        f = f / base
        scatter = mad(f)
        if scatter <= 0 or scatter > 0.1:
            continue
        dy = np.maximum(e / np.median(e), 0.5) * scatter
        # Keep deep eclipses for vetting while clipping upward spikes.
        if mode == "inverted":
            use = np.abs(f - 1) < 6 * scatter
            f = 2 - f
        else:
            use = (f < 1 + 6 * scatter) & (f > 1 - max(0.03, 10 * scatter))
        if mode == "injected":
            f[np.abs((t - 132.45 + 3.617 / 2) % 3.617 - 3.617 / 2) < 0.055] -= 0.005
        parts.append(np.column_stack([t, f, dy, s, np.full(len(t), q)])[use])
    if not parts:
        return np.empty((5, 0))
    arr = np.concatenate(parts)
    return arr[arr[:, 0].argsort()].T


def search(t, f, dy):
    bls = BoxLeastSquares(t, f, dy)
    p = np.geomspace(PARAMS["min_days"], PARAMS["max_days"], PARAMS["grid"])
    result = bls.power(p, PARAMS["durations"], oversample=5)
    power = result.power.copy()
    peaks = []
    for _ in range(8):
        j = np.nanargmax(power)
        peaks.append({"days": float(p[j]), "snr": float(result.depth_snr[j])})
        power[abs(p - p[j]) < 0.005 * p[j]] = 0
    mid = peaks[0]["days"]
    scan = bls.power(
        mid * np.linspace(0.99985, 1.00015, 151),
        [0.05, 0.065, 0.08, 0.095, 0.11, 0.13, 0.16, 0.19, 0.22],
        oversample=10,
    )
    i = np.nanargmax(scan.power)
    period, duration, epoch, snr = [
        float(x[i])
        for x in (scan.period, scan.duration, scan.transit_time, scan.depth_snr)
    ]
    if not np.isfinite([period, duration, epoch, snr]).all():
        raise ValueError("Undefined BLS solution")
    return period, duration, epoch, snr, peaks


def depth(vals, inside, out):
    if not np.all(np.isfinite(vals)):
        return None
    base = np.median(vals[out])
    if base <= 0:
        return None
    return round(float(1 - np.mean(vals[inside]) / base) * 1e6, 4)


def events(arr, p, d, epoch):
    """Equal weight per opportunity. Use a local continuum on both sides."""
    t, f, dy, s, q = arr
    rows = []
    for n in range(
        int(np.ceil((t[0] - epoch) / p)), int(np.floor((t[-1] - epoch) / p)) + 1
    ):
        center = epoch + n * p
        half = min(2.5 * d, 0.48 * p)
        lo, hi = np.searchsorted(t, [center - half, center + half])
        diff = t[lo:hi] - center
        inside = abs(diff) < 0.5 * d
        left = diff < -0.85 * d
        right = diff > 0.85 * d
        out = left | right
        if inside.sum() < 2 or left.sum() < 2 or right.sum() < 2:
            continue

        err = np.median(dy[lo:hi]) * np.sqrt(1 / inside.sum() + 1.57 / out.sum()) * 1e6
        rows.append(
            {
                "cycle": n,
                "bkjd": round(center, 7),
                "quarter": int(q[lo:hi][inside][0]),
                "points": int(inside.sum()),
                "depth_ppm": depth(f[lo:hi], inside, out),
                "sap_ppm": depth(s[lo:hi], inside, out),
                "error_ppm": round(float(err), 4),
            }
        )
    return rows


def estimate(rows):
    valid = [x for x in rows if x.get("depth_ppm") is not None]
    if len(valid) < 2:
        return {"n": len(valid), "depth": None, "error": None, "snr": None}
    y = np.array([x["depth_ppm"] for x in valid], dtype=float)
    # A floor from propagated cadence noise, or the measured event scatter if larger.
    se = max(
        np.std(y, ddof=1), np.sqrt(np.mean([x["error_ppm"] ** 2 for x in valid])), 1e-5
    ) / np.sqrt(len(y))
    return {
        "n": len(y),
        "depth": round(float(y.mean()), 3),
        "error": round(float(se), 3),
        "snr": round(float(y.mean() / se), 3),
        "positive": int((y > 0).sum()),
    }


@lru_cache(maxsize=3)
def catalog(path):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    if len(rows) < 5000:
        raise ValueError("Catalogue incomplete")
    return rows, np.array(
        [[float(r["ra"]), float(r["dec"]), int(r["kepid"])] for r in rows]
    )


def nearby(paths, kic, ra, dec, p):
    matches = []
    for source in ("koi", "tce"):
        rows, pos = catalog(paths[source])
        dist = 3600 * np.hypot(
            ((pos[:, 0] - ra + 180) % 360 - 180) * np.cos(np.radians(dec)),
            pos[:, 1] - dec,
        )
        for i in np.flatnonzero((dist < 60) | (pos[:, 2] == kic)):
            r = rows[i]
            if not r[source + "_period"]:
                continue
            period = float(r[source + "_period"])
            if period <= 0:
                continue
            alias = next(
                (
                    a
                    for a in [1, 0.5, 2, 1 / 3, 3, 0.25, 4]
                    if abs(p / period / a - 1) < 0.002
                ),
                None,
            )
            same = int(r["kepid"]) == kic
            if same or alias:
                matches.append(
                    {
                        "kic": int(r["kepid"]),
                        "catalog": source,
                        "arcsec": round(float(dist[i]), 2),
                        "name": r.get("kepoi_name", f"TCE {r.get('tce_plnt_num')}"),
                        "period": period,
                        "disposition": r.get("koi_disposition", "threshold event"),
                        "ratio": alias,
                        "same_star": same,
                    }
                )
    return matches


def analyze(paths, params):
    kic = params["kic"]
    mode = params["mode"]
    with fits.open(paths["curve"]) as hdus:
        h = hdus[0].header
        if h["KEPLERID"] != kic or h["HLSPID"] != "KBONUS-BKG":
            raise ValueError("Wrong Kepler product")
        data = hdus[1].data
        arr = series(data, mode)
        input_points = len(data)
    ra, dec = h["RA_OBJ"], h["DEC_OBJ"]
    early = arr[4] <= PARAMS["last_training_quarter"]
    train, hold = arr[:, early], arr[:, ~early]
    result = {
        "title": f"KIC {kic}",
        "kind": "Kepler",
        "kic": kic,
        "ra": ra,
        "dec": dec,
        "gaia": h.get("GAIAID"),
        "original_target": h.get("TPFORG"),
        "mode": mode,
        "input_points": input_points,
        "points": arr.shape[1],
        "training_points": int(early.sum()),
        "held_points": int((~early).sum()),
        "settings": PARAMS,
    }
    if min(train.shape[1], hold.shape[1]) < 800 or np.ptp(train[0]) < 100:
        return dict(
            result,
            status="Insufficient data",
            score=0,
            flags=["Too few clean samples or too short a baseline"],
        )
    p, d, e, snr, peaks = search(*train[:3])
    a, b = events(train, p, d, e), events(hold, p, d, e)
    all_rows = a + b
    tr, te = estimate(a), estimate(b)
    even, odd = [estimate([r for r in all_rows if r["cycle"] % 2 == z]) for z in (0, 1)]
    secondary = estimate(events(arr, p, d, e + p / 2))
    z = None
    if even["error"] and odd["error"]:
        z = round(
            float(
                abs(even["depth"] - odd["depth"])
                / np.hypot(even["error"], odd["error"])
            ),
            3,
        )
    sample = [r["sap_ppm"] for r in all_rows if r["sap_ppm"] is not None]
    matches = nearby(paths, kic, ra, dec, p)

    # A broad trough can look strong in a box search even when smooth
    # variability is a better fit. Evaluate both windows at the frozen period.
    def harmonic(window):
        stats = BoxLeastSquares(*window[:3]).compute_stats(p, d, e)
        val = float(stats["harmonic_delta_log_likelihood"])
        return round(val, 3) if np.isfinite(val) else None

    early_harmonic, late_harmonic = harmonic(train), harmonic(hold)
    flagged = []
    if d / p > PARAMS["max_duty"]:
        flagged.append("Broad dip over 15% of cycle")
    if (
        early_harmonic is not None
        and late_harmonic is not None
        and early_harmonic > 0
        and late_harmonic > 0
    ):
        flagged.append("Sine wave fits both windows better")
    if (secondary["snr"] or 0) < -5:
        flagged.append("Half-cycle brightening")
    if min(tr["n"], te["n"]) < PARAMS["min_events"]:
        flagged.append("Sparse event coverage")
    if snr < PARAMS["search_snr"] or (tr["snr"] or 0) < 5:
        flagged.append("Weak early signal")
    if (te["snr"] or 0) < PARAMS["hold_snr"]:
        flagged.append("Weak later signal")
    if te.get("positive", 0) < 0.6 * te["n"]:
        flagged.append("Inconsistent later events")
    if z is None or z > 3:
        flagged.append("Check alternating depths")
    if secondary["snr"] is None or secondary["snr"] > 4:
        flagged.append("Check secondary eclipse")
    if (te["depth"] or 0) > 30000:
        flagged.append("Deep eclipse")
    if (
        te["depth"] is not None
        and tr["depth"] is not None
        and abs(tr["depth"] - te["depth"]) > 4 * np.hypot(tr["error"], te["error"])
    ):
        flagged.append("Depth varies between windows")
    if mode != "observed":
        status = mode.title() + " control"
    elif any(x["ratio"] for x in matches):
        status = "Catalog overlap"
    elif kic in PUBLIC:
        status = "Reported target"
    elif flagged:
        status = "Screened out"
    else:
        status = "Needs review"

    # Fold both windows separately, never refit using the held data.
    def plot(window):
        t, y = window[:2]
        phase = ((t - e + p / 2) % p - p / 2) / d
        edges = np.linspace(-2, 2, 49)
        bins = np.digitize(phase, edges)
        return [
            round(float(np.mean(y[bins == i]) - 1) * 1e6, 2)
            if (bins == i).any()
            else None
            for i in range(1, len(edges))
        ]

    return dict(
        result,
        status=status,
        reported_target=PUBLIC.get(kic),
        score=te["snr"] or 0,
        period=p,
        hours=d * 24,
        epoch=e,
        bls_snr=snr,
        peaks=peaks,
        training=tr,
        holdout=te,
        odd=odd,
        even=even,
        odd_even_z=z,
        secondary=secondary,
        duty_percent=round(d / p * 100, 3),
        harmonic_early=early_harmonic,
        harmonic_late=late_harmonic,
        flags=flagged,
        matches=matches,
        raw_aperture_median_ppm=round(float(np.median(sample)), 2) if sample else None,
        early_plot=plot(train),
        late_plot=plot(hold),
        events=all_rows,
    )
