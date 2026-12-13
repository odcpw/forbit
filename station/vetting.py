"""Kepler review diagnostics. Only early quarters select a secondary phase."""

import numpy as np
import transit


def samples(data):
    """Keep deep eclipses even when the initial period search clipped them."""
    parts = []
    for q in np.unique(data["QUARTER"]):
        mask = (
            (data["QUARTER"] == q)
            & (data["SAP_QUALITY"] == 0)
            & (data["FLATTEN_MASK"] == 0)
        )
        t, f, s, err = [
            data[name][mask].astype(float)
            for name in ("TIME", "PSF_FLAT_FLUX", "SAP_FLUX", "PSF_FLAT_FLUX_ERR")
        ]
        good = np.isfinite(t + f + err) & (f > 0) & (err > 0)
        if good.sum() < 100:
            continue
        good &= err < 5 * np.median(err[good])
        if good.sum() < 100:
            continue
        t, f, s = t[good], f[good], s[good]
        f /= np.median(f)
        noise = transit.mad(f)
        if not 0 < noise <= 0.1:
            continue
        parts.append(np.array([t, f, s, np.full(len(t), noise), np.full(len(t), q)]))
    return np.hstack(parts) if parts else np.empty((5, 0))


def secondary_phase(early, period, duration, epoch):
    """Box scan outside the primary. Shortlist one phase and width before validation."""
    if not early.shape[1]:
        return None
    t, f, _, noise, _ = early
    size = int(np.ceil(6 * period / duration))
    phase = ((t - epoch) / period) % 1
    bins = np.minimum((phase * size).astype(int), size - 1)
    # Limit leverage of individual spikes on phase selection.
    weight = np.bincount(bins, np.clip((1 - f) / noise, -15, 15), minlength=size)
    count = np.bincount(bins, minlength=size)
    weight = np.r_[0, weight.cumsum()]
    count = np.r_[0, count.cumsum()]
    best = None
    for width in (4, 6, 9):
        n = count[width:] - count[:-width]
        centers = (np.arange(len(n)) + width / 2) / size
        distance = np.minimum(centers, 1 - centers) * period
        # Leave both continuum windows room for at least two long cadences.
        # A masked primary cannot serve as a secondary's local baseline.
        margin = 0.85 * period * width / size + 2 * 0.0204336
        usable = (distance > 1.25 * duration + margin) & (n >= 10)
        if not usable.any():
            continue
        score = (weight[width:] - weight[:-width]) / np.sqrt(np.maximum(n, 1))
        i = np.argmax(np.where(usable, score, -np.inf))
        if best is None or score[i] > best[0]:
            best = score[i], float(centers[i]), float(period * width / size)
    return best[1:] if best else None


def depths(arr, period, duration, epoch, paired):
    """Equal event weights. Match both apertures on exactly the same cadences."""
    t, f, sap, noise, q = arr
    cycles = np.rint((t - epoch) / period)
    x = (t - epoch - cycles * period) / duration
    ok = (abs(x) < 2.5) & (abs(x) * duration < 0.48 * period)
    if paired:
        ok &= np.isfinite(sap) & (sap > 0)
    if not ok.any():
        return None
    x, f, sap, noise, q = (v[ok] for v in (x, f, sap, noise, q))
    # Windows may meet a spacecraft roll. Never mix their flux baselines.
    _, group = np.unique(cycles[ok] * 32 + q, return_inverse=True)

    def total(a):
        return np.bincount(group, a.astype(float))

    inside, left, right = abs(x) < 0.5, x < -0.85, x > 0.85
    n, nl, nr = map(total, (inside, left, right))
    valid = (n >= 2) & (nl >= 2) & (nr >= 2)
    if valid.sum() < 5 or len(np.unique(q[valid[group]])) < 2:
        return None

    def mean(a, where, count):
        return total(a * where)[valid] / count[valid]

    def depth(a):
        baseline = 0.5 * (mean(a, left, nl) + mean(a, right, nr))
        return (1 - mean(a, inside, n) / baseline) * 1e6

    psf = depth(f)
    floor = mean(noise, inside, n) * 1e6 / np.sqrt(n[valid])

    def snr(y):
        scatter = max(np.std(y, ddof=1), np.sqrt(np.mean(floor**2)))
        return round(float(np.mean(y) * np.sqrt(len(y)) / scatter), 3)

    result = {
        "events": len(psf),
        "psf_ppm": round(float(psf.mean()), 2),
        "snr": snr(psf),
    }
    if paired:
        raw = depth(sap)
        # Much deeper in the inclusive aperture is suspicious. A shallower SAP
        # signal can simply be ordinary dilution by neighbors.
        result.update(
            sap_ppm=round(float(raw.mean()), 2), excess_snr=snr(raw - 1.5 * psf)
        )
    return result


def assess(data, period, hours, epoch):
    """Heuristic review holds, never probabilities or object classifications."""
    d = hours / 24
    if (
        not np.isfinite([period, d, epoch]).all()
        or not 0 < d < period * 0.2
        or period / d > 10000
    ):
        return {
            "state": "incomplete",
            "blockers": ["Cannot check this transit geometry"],
        }
    a = samples(data)
    early = a[4] <= transit.PARAMS["last_training_quarter"]
    outside = abs((a[0] - epoch + 0.5 * period) % period - 0.5 * period) > 1.25 * d
    proposal = secondary_phase(a[:, early & outside], period, d, epoch)
    apertures, secondary = {}, {}
    for label, window in (("early", early), ("late", ~early)):
        apertures[label] = depths(a[:, window], period, d, epoch, True)
        if proposal:
            phase, width = proposal
            secondary.update(phase=phase, hours=24 * width)
            secondary[label] = depths(
                a[:, window & outside], period, width, epoch + phase * period, False
            )
    flags, missing = [], []
    if not all(apertures.values()):
        missing.append("Insufficient paired aperture coverage")
    elif apertures["early"]["excess_snr"] >= 5 and apertures["late"]["excess_snr"] >= 3:
        flags.append(
            "Deeper signal in the wide aperture across both windows. Check blending"
        )
    if not secondary.get("early") or not secondary.get("late"):
        missing.append("Insufficient coverage for a secondary eclipse check")
    elif secondary["early"]["snr"] >= 6 and secondary["late"]["snr"] >= 3:
        flags.append(
            f"Second dip repeats at phase {secondary['phase']:.3f}. Check an eclipsing binary"
        )
    return {
        "state": "flagged" if flags else "incomplete" if missing else "clear",
        "blockers": flags + missing,
        "apertures": apertures,
        "secondary": secondary,
    }
