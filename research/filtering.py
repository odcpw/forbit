"""Experimental proposal-only detrending. Original measurements decide acceptance."""

import numpy as np
from scipy.signal import savgol_filter


def transform(early):
    # Never smooth across a downlink or quarter boundary. Use symmetric windows
    # within each run and recompute the typical uncertainty after projection.
    t, y, err, _, q = early
    out = early.copy()
    cut = np.flatnonzero((np.diff(t) > 0.055) | (np.diff(q) != 0)) + 1
    # Avoid poorly constrained fits at short fragments or the edge of a gap.
    for i, j in zip(np.r_[0, cut], np.r_[cut, len(t)]):
        if j - i < 61:
            out[2, i:j] *= 5
            continue
        part = y[i:j]
        residual = part - savgol_filter(part, 61, 2)
        # The quadratic projection suppresses smooth rotational variability.
        # A soft cap limits the influence of isolated glitches on folded scores.
        noise = 1.4826 * np.median(abs(residual - np.median(residual)))
        if noise <= 0:
            continue
        out[1, i:j] = 1 + 8 * noise * np.tanh(residual / (8 * noise))
        out[2, i:j] *= noise / np.median(err[i:j])
        out[2, i : i + 15] *= 1.6
        out[2, j - 15 : j] *= 1.6
    return out
