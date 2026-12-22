"""Profile a nuisance clock times a single source image, without a Kronecker matrix."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "separation"))
import detector as old

ARMS = ("temporal", "separated", "serial", "joint")


def projections(u, v, rho, h):
    """Two sufficient score time series after removing the neighbour clock."""
    nuisance = h @ (h.T @ v)
    return u - rho * nuisance, v - nuisance


def search(t, period, duration, base, h, pair, rho):
    """Return two phases, or abstentions. Each bin has its own profile information."""
    u, v = pair.T
    joint, rival = projections(u, v, rho, h)
    clean = old.remove(u, h)
    serial = (clean - rho * rival) / np.sqrt(1 - rho * rho)
    bins = int(np.ceil(period * 10 / duration))
    width = round(bins * duration / period)
    idx = np.minimum((np.remainder(t, period) * bins / period).astype(int), bins - 1)

    def sums(values):
        z = np.bincount(idx, values, minlength=bins)
        x = np.cumsum(np.r_[0.0, z, z[: width - 1]])
        return x[width:] - x[:-width]

    mass = sums(np.ones(len(t)))
    info = mass - sum(sums(b) ** 2 for b in base.T)
    loss = sum((sums(b) ** 2 for b in h.T), start=np.zeros_like(info))
    filtered = info - loss
    # Require that the competing position is identifiable even in a clock alias.
    valid = (mass >= 6) & (filtered > 0.4 * mass)

    def contrast(y, information):
        return -sums(y) / np.sqrt(np.maximum(information, 1))

    def phase(series, raw, target):
        scale = max(1.0, 1.4826 * np.median(abs(series - np.median(series))))
        j = int(np.argmax(np.where(valid, raw, -np.inf)))
        if not valid[j] or raw[j] < 5.5 * scale or target[j] <= 0:
            return None
        if target[j] ** 2 - max(0, rival_z[j]) ** 2 < 9:
            return None
        epoch = float(((j + width / 2) * period / bins) % period)
        event = (idx - j) % bins < width
        cycle = np.rint((t[event] - epoch) / period).astype(int)
        parts = np.bincount(cycle - cycle.min(), -series[event])
        if (parts > 0).sum() < 3 or parts.max() > 0.65 * parts.sum():
            return None
        return epoch

    rival_z = contrast(rival, filtered)
    joint_z = contrast(joint, info - rho**2 * loss)
    return {
        "serial": phase(serial, contrast(serial, filtered), contrast(clean, filtered)),
        "joint": phase(joint, joint_z, joint_z),
    }


def predict(t, cube, error, xy, period, duration):
    """Only data, two locations, period and duration cross this interface."""
    y, x = np.indices(cube.shape[1:])
    pixels = np.column_stack((x.ravel(), y.ravel()))
    values = cube.reshape(len(t), -1)
    noise = np.median(error.reshape(values.shape), axis=0)
    # TESSCut has no reliable attitude channel here. Give both old arms zeros.
    old_result = old.forecast(
        t, cube, error, xy, np.zeros((len(t), 2)), period, duration
    )
    result = {k: old_result[k] for k in ("separated", "temporal")}
    try:
        _, profiles = old.spatial(pixels, xy, noise)
    except ValueError:
        return {**result, "serial": None, "joint": None}
    rho = float((profiles[:, 0] * noise) @ (profiles[:, 1] * noise))
    # Linear splines remove slow drift in both experimental arms.
    knots = np.arange(1.0, t[-1] - t[0], 1.0) + t[0]
    base = old.basis(
        np.column_stack((np.ones(len(t)), t, np.maximum(t[:, None] - knots, 0)))
    )
    pair = old.remove(values @ profiles, base)
    f = old.strongest(t, pair[:, 1] - rho * pair[:, 0])
    h = old.basis(old.remove(old.harmonics(t, f), base)) if f else np.empty((len(t), 0))
    return {**result, **search(t, period, duration, base, h, pair, rho)}
