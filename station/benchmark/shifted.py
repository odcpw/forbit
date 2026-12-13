"""Conditional null-signal templates on untouched later-quarter flux."""

import numpy as np
from process_noise import Noise


def templates(t, mode, rng, draws):
    p = mode["period"]
    width = mode["map_days"]
    epoch = mode["epoch"]
    if not 0 < width < 0.15 * p or width < 0.0204336:
        raise ValueError("Unsupported duty cycle")
    cycles = np.rint((t - epoch) / p).astype(int)
    x = t - epoch - cycles * p
    # Alternate directions between successive orbits. Keep each complete
    # exposure-integrated box inside its own cycle and off the periodic box.
    half = (width + 0.0204336) / 2
    low = 2 * width
    high = min(0.5 * p - half, 5 * width)
    if low >= high:
        raise ValueError("Overlapping null windows")
    n = np.arange(cycles.min(), cycles.max() + 1)
    shifts = np.zeros((len(n), draws + 1))
    shifts[:, 1:] = (1 - 2 * (n[:, None] % 2)) * rng.uniform(
        low, high, size=(len(n), draws)
    )
    d = abs(x[:, None] - shifts[cycles - n[0]])
    return np.clip(0.5 + (width / 2 - d) / 0.0204336, 0, 1)


def check(late, mode, seed, draws=31):
    """Score the fixed first mode and its displaced copies with identical GLS.

    This diagnostic is conditional on early selection. It cannot calibrate
    the full search or exclude strictly periodic eclipsing binaries.
    """
    if np.any(late[4] <= 11) or draws < 1:
        raise ValueError("Need independent later quarters")
    gp = Noise(late)
    matrix = templates(gp.t, mode, np.random.default_rng(seed), draws)
    u, v = gp.information(matrix)
    u, v = u.sum(axis=0), v.sum(axis=0)
    if np.any(v <= 0) or not np.isfinite(v + u).all():
        return dict(status="insufficient coverage")
    snr = u / np.sqrt(v)
    return dict(
        status="scored",
        snr=float(snr[0]),
        draws=draws,
        exceed=int(np.sum(snr[1:] >= snr[0])),
        maximum=float(max(snr[1:])),
    )
