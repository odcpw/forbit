"""Independent CPU period proposals from a harmonically summed transit filter."""

import numpy as np
from astropy.timeseries import BoxLeastSquares
from scipy.fft import irfft, next_fast_len, rfft
from scipy.signal import find_peaks

LO, HI = 1.2, 7.0


def spectrum(t, values):
    """Convolve a folded light curve with finite-duration boxes in Fourier space.

    Only for proposals. Exact timestamps, gaps and noise enter subsequent fits.
    No interpolation across gaps. Every datum contributes to two adjacent bins.
    """
    span = t[-1] - t[0]
    if not 30 < span < 320:
        raise ValueError("Outside the early LLC benchmark window")
    step = 0.014
    n = next_fast_len(int(np.ceil(80 * span / step)), real=True)
    x = (t - t[0]) / step
    ix = x.astype(int)
    f = x - ix
    s = np.bincount(ix, weights=values * (1 - f), minlength=ix[-1] + 2)
    s += np.bincount(ix + 1, weights=values * f)
    fourier = rfft(s.astype(np.float32), n)
    scale = n * step
    ids = np.arange(int(scale / HI), int(scale / LO) + 2)
    periods = scale / ids
    # Low frequencies admit more resolved harmonics. Suppress harmonics
    # above the effective long-cadence Nyquist limit.
    m = np.arange(37)
    harmonics = fourier[ids[:, None] * m]
    harmonics[:, 0] = 0
    harmonics[m[None, :] > 24 * periods[:, None]] = 0
    duty = (0.0756 * periods ** (-2 / 3)).astype(np.float32)
    out = []
    for factor in (0.65, 1.35):
        q = factor * duty[:, None]
        kernel = np.sinc(q * m.astype(np.float32)) * np.sqrt(q / (1 - q))
        phase = irfft(harmonics * kernel, n=96, axis=1)
        out.append(phase.max(axis=1))
    return periods, np.stack(out)


def seeds(noise):
    period, bank = spectrum(noise.t, noise.fold)
    picked = []
    # Keep separate short/narrow and broad modes even if the highest
    # scoring source has many harmonics. Do not discard integer ratios.
    for band in bank:
        maxima = find_peaks(band)[0]
        count = 0
        for n in maxima[np.argsort(-band[maxima])]:
            p = float(period[n])
            if all(abs(p / q - 1) > 0.0012 for q in picked):
                picked.append(p)
                count += 1
                if count == 6:
                    break
    return picked


def proposals(noise, dy, archived):
    if np.any(noise.quarters > 11):
        raise ValueError("Late quarter in search")
    t = noise.t
    found = seeds(noise)
    # Convert precision-weighted residuals back to fractional flux for
    # local epoch/width estimates. Use exactly the observed cadence times.
    residual = 1 - noise.datum / noise.weights
    bls = BoxLeastSquares(t, residual, dy=dy)
    trials = []
    for source, candidates in (("comb", found), ("archive", archived)):
        for p in candidates:
            if not np.isfinite(p) or p <= 0:
                raise ValueError("Invalid seed")
            if not LO * 0.999 <= p <= HI * 1.001:
                continue
            if any(abs(p / v["seed"] - 1) < 0.0001 for v in trials):
                continue
            trials.append(dict(source=source, seed=float(p)))
    if not trials:
        return []
    width = max(0.00018, 0.044 / np.ptp(t))
    grid = np.array([v["seed"] for v in trials])[:, None] * np.linspace(
        1 - width, 1 + width, 41
    )
    fit = bls.power(
        grid.ravel(), [0.04, 0.06, 0.08, 0.11, 0.15, 0.21, 0.29], oversample=6
    )
    best = (
        np.argmax(fit.power.reshape(grid.shape), axis=1)
        + np.arange(len(trials)) * grid.shape[1]
    )
    for i, j in enumerate(best):
        trials[i].update(
            period=float(fit.period[j]),
            duration=float(fit.duration[j]),
            epoch=float(fit.transit_time[j]),
        )
    return [m for m in trials if LO <= m["period"] <= HI]
