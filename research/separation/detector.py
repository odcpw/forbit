"""Conditional transit search with paired time and pixel projections."""

import numpy as np
from astropy.timeseries import LombScargle
from scipy.special import ndtr


def response(pixels, xy, widths=(0.74, 0.74)):
    """Integral over each unit-square pixel. Columns are catalogue sources."""
    delta = np.asarray(pixels)[:, None, :] - np.atleast_2d(xy)[None, :, :]
    return np.prod(ndtr((delta + 0.5) / widths) - ndtr((delta - 0.5) / widths), axis=-1)


def basis(a):
    u, s, _ = np.linalg.svd(a, full_matrices=False)
    return u[:, s > s[0] * 1e-9]


def remove(x, q):
    return x - q @ (q.T @ x)


def time_design(t, offsets):
    dx, dy = offsets.T
    return np.column_stack(
        (np.ones(len(t)), (t - t.mean()) / np.ptp(t), dx, dy, dx**2, dx * dy, dy**2)
    )


def harmonics(t, fundamental, order=6):
    theta = 2 * np.pi * fundamental * (t - t[0])[:, None] * np.arange(1, order + 1)
    return np.column_stack((np.sin(theta), np.cos(theta)))


def strongest(t, y):
    f = np.linspace(0.13, 6.0, 1601)
    ls = LombScargle(t, y)
    power = ls.power(f, method="fast")
    j = int(np.argmax(power))
    if not np.isfinite(power[j]) or power[j] < 0.04:
        return None
    # Three-point interpolation of a resolved maximum.
    offset = 0
    if 0 < j < len(f) - 1:
        a, b, c = power[j - 1 : j + 2]
        if 2 * b > a + c:
            offset = 0.5 * (c - a) / (2 * b - a - c)
    return (f[j] + offset * (f[1] - f[0])) / 2


def spatial(pixels, xy, noise, widths=(0.74, 0.74)):
    """Flux contrasts in raw units with exact nulls on the other footprints."""
    P = response(pixels, xy, widths)
    A = np.column_stack((P, np.ones(len(P)))) / noise[:, None]
    if np.linalg.cond(A / np.linalg.norm(A, axis=0)) > 100:
        raise ValueError("indistinguishable footprints")
    weights = np.linalg.pinv(A)[:-1] / noise
    # Single-source alternatives after projecting out uniform background.
    profiles = remove(A[:, :-1], basis(A[:, [-1]]))
    profiles /= np.linalg.norm(profiles, axis=0)
    return weights, profiles / noise[:, None]


def search(t, flux, noise, q, p, d):
    """Circular box sums for the projected template, at fixed exposure budget."""
    y = remove(flux, q)
    scale = max(noise, 1.4826 * np.median(abs(y - np.median(y))))
    bins = int(np.ceil(p * 10 / d))
    width = round(bins * d / p)
    index = np.minimum((np.remainder(t, p) * bins / p).astype(int), bins - 1)

    def totals(values):
        b = np.bincount(index, values, minlength=bins)
        c = np.cumsum(np.r_[0.0, b, b[: width - 1]])
        return c[width:] - c[:-width]

    mass = totals(np.ones(len(t)))
    overlap = np.column_stack([totals(a) for a in q.T])
    info = mass - np.sum(overlap**2, axis=1)
    good = (mass >= 6) & (info > 0.4 * mass)
    z = np.where(good, -totals(y) / (scale * np.sqrt(np.maximum(info, 1))), -np.inf)
    j = int(np.argmax(z))
    if z[j] < 5.5:
        return None
    epoch = ((j + width / 2) * p / bins) % p
    event = (index - j) % bins < width
    # Discount candidates that owe most of their evidence to one extreme dip.
    cycle = np.rint((t[event] - epoch) / p).astype(int)
    sums = np.bincount(cycle - cycle.min(), -y[event])
    if (sums > 0).sum() < 3 or np.max(sums) > 0.65 * sums.sum():
        return None
    contrast = -remove(event.astype(float), q)
    return float(epoch), contrast


def forecast(t, cube, sigma, xy, offsets, period, duration):
    """Use only measured pixels, catalogue geometry, period and duration."""
    t = np.asarray(t, dtype=float)
    xy = np.asarray(xy, dtype=float)
    offsets = np.asarray(offsets, dtype=float)
    values = np.asarray(cube, dtype=float).reshape(len(t), -1)
    err = np.asarray(sigma, dtype=float).reshape(values.shape)
    if not (
        np.all(np.diff(t) > 0)
        and 0 < duration < period / 4
        and xy.shape == (2, 2)
        and np.isfinite(values).all()
        and np.isfinite(err).all()
        and np.min(err) > 0
    ):
        raise ValueError("invalid pixel series")
    y, x = np.indices(cube.shape[1:])
    pixels = np.column_stack((x.ravel(), y.ravel()))
    noise = np.median(err, axis=0)
    aperture = (np.linalg.norm(pixels - xy[0], axis=1) <= 1.5).astype(float)
    # Give every arm a zero response to an arbitrary uniform sky. Use
    # background pixels outside both cores and propagate their photon noise.
    far = np.linalg.norm(pixels[:, None, :] - xy[None, :, :], axis=-1).min(axis=1) > 2.5
    if not far.any() or not aperture.any():
        raise ValueError("insufficient off-source pixels")
    sky = far / noise**2
    aperture -= aperture.sum() * sky / sky.sum()
    design = time_design(t, offsets)
    q = basis(design)
    centered = values - np.mean(values, axis=0)
    result = {}

    def estimate(name, w, Q):
        fit = search(t, centered @ w, np.linalg.norm(noise * w), Q, period, duration)
        result[name] = None if fit is None else fit[0]
        return fit

    estimate("aperture", aperture, q)
    try:
        weights, profiles = spatial(pixels, xy, noise)
    except ValueError:
        weights = None
    neighbour = aperture if weights is None else weights[1]
    frequency = strongest(t, remove(centered @ neighbour, q))
    if frequency:
        q = basis(np.column_stack((design, harmonics(t, frequency))))
    estimate("temporal", aperture, q)
    result["separated"] = None
    if weights is not None:
        fit = estimate("separated", weights[0], q)
        if fit is not None:
            # Same transit train, competing positions. The sign is fixed to dimming.
            z = fit[1] @ centered @ profiles / np.linalg.norm(fit[1])
            if z[0] <= 0 or z[0] ** 2 - max(0, z[1]) ** 2 < 9:
                result["separated"] = None
    return result
