"""05. Distance from a fixed eclipse forecast to a rival with free depths.

The inputs are forecasts on the same observation mask, never measured flux.
See Theory.md for the corruption model, derivation and limits.
"""

from itertools import combinations, islice
from operator import index

import numpy as np


def _project(t, model, sigma, group, first):
    """Remove a separate weighted intercept and slope in each block."""
    weight = np.broadcast_to(1 / sigma**2, t.shape)
    mass = np.bincount(group, weight)

    def center(v):
        # Anchor first, even for time stamps expressed as large Julian dates.
        diff = v - v[first[group]]
        return diff - (np.bincount(group, weight * diff) / mass)[group]

    dt = center(t)
    norm = np.bincount(group, weight * dt * dt)
    saturated = np.bincount(group) <= 1 + (norm > 0).astype(int)
    for col in model.T:
        v = center(col)
        cross = np.bincount(group, weight * dt * v)
        slope = np.divide(cross, norm, out=np.zeros_like(norm), where=norm > 0)
        # A free rival depth can amplify roundoff in a purely affine column.
        scale = np.bincount(group, weight * col * col)
        col[:] = (v - dt * slope[group]) / sigma
        tiny = np.bincount(group, col * col) <= (64 * np.finfo(float).eps)**2 * scale
        col[tiny[group]] = 0
    model[saturated[group]] = 0


def _cuts(n, k):
    """Enumerate small block cuts in batches, with a fast path for b=1."""
    if k == 0:
        yield np.empty((1, 0), dtype=int)
    elif k == 2 and n <= 128:
        yield np.array(np.triu_indices(n, 1)).T
    else:
        stream = combinations(range(n), k)
        while batch := list(islice(stream, max(1, 65536 // n))):
            yield np.array(batch)


def _ray(dot, norm):
    return np.divide(np.maximum(dot, 0), norm, out=np.zeros_like(dot), where=norm > 0)


def _closest(model, group, k):
    """Profile one or two global nonnegative rival depths after every cut."""
    n = int(group.max()) + 1
    if n <= k:
        return 0.0
    row, col = np.triu_indices(model.shape[1])
    grams = np.stack([np.bincount(group, model[:, i] * model[:, j])
                      for i, j in zip(row, col)], axis=1)
    best = np.inf
    for cuts in _cuts(n, k):
        keep = np.ones((len(cuts), n), dtype=bool)
        keep[np.arange(len(cuts))[:, None], cuts] = False
        # Sum retained terms directly. Subtracting a bright deleted eclipse
        # from the total can erase a faint retained one.
        g = (keep @ grams).T
        if model.shape[1] == 2:
            xx, xy, yy = g
            a = _ray(xy, yy)
            energy = xx - xy * a
            coeff = a[:, None]
        else:
            xx, xy, xz, yy, yz, zz = g
            a, b = _ray(xy, yy), _ray(xz, zz)
            use_y = xy * a >= xz * b
            a[~use_y], b[use_y] = 0, 0
            det = yy * zz - yz**2
            direct = det > 1e-7 * yy * zz
            u, v = xy * zz - xz * yz, xz * yy - xy * yz
            inside = direct & (u > 0) & (v > 0)
            a[inside], b[inside] = u[inside] / det[inside], v[inside] / det[inside]
            energy = xx - xy * a - xz * b
            coeff = np.column_stack((a, b))
            # Near collinearity makes the two-dimensional normal equations
            # unreliable. Check the interior in sample space against both rays.
            for j in np.flatnonzero(~direct & (yy > 0) & (zz > 0)):
                rows = model[keep[j, group]]
                design = rows[:, 1:] / np.sqrt([yy[j], zz[j]])
                fit = np.linalg.lstsq(design, rows[:, 0], rcond=None)[0]
                if np.all(fit > 0):
                    best = min(best, np.linalg.norm(rows[:, 0] - design @ fit))
        # Re-evaluate the selected candidate in sample space. Identical
        # forecasts can otherwise appear different through cancellation.
        j = np.argmin(energy)
        rows = model[keep[j, group]]
        best = min(best, np.linalg.norm(rows[:, 0] - rows[:, 1:] @ coeff[j]))
    return float(best)


def distance(t, primary, rival, sigma, block, *, bad=1):
    """Return separation in noise units, allowing bad whole blocks per model.

    primary is a fixed (n,) forecast in the same units as sigma (scalar or
    vector). rival is an (n,) or (n, 2) profile, with the same sign convention.
    Both use all observed times t. Block labels are finite numbers. The usual
    budgets are 0 and 1. Larger budgets have combinatorial cost.
    """
    t, primary, rival, sigma = (np.asarray(x, dtype=float) for x in (t, primary, rival, sigma))
    block = np.asarray(block)
    bad = index(bad)
    if (t.ndim != 1 or not t.size or t.shape != primary.shape or block.shape != t.shape
            or rival.shape not in (t.shape, (t.size, 1), (t.size, 2))
            or sigma.shape not in ((), t.shape) or bad < 0):
        raise ValueError("invalid forecast dimensions or block budget")
    if np.any(sigma <= 0) or not all(np.isfinite(x).all() for x in (t, primary, rival, sigma, block)):
        raise ValueError("finite forecasts, times, blocks and positive finite noise required")
    _, first, group = np.unique(block, return_index=True, return_inverse=True)
    model = np.column_stack((primary, rival))
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        _project(t, model, sigma, group, first)
        return _closest(model, group, 2 * bad)


def _check():
    """Independent small-case calculation with explicit baseline columns."""
    from scipy.optimize import nnls

    # Six observed eclipses. A rival predicting only alternate events still
    # misses one after two deletions. One lost visit removes that distinction.
    t = np.arange(30)
    g = t // 5
    x = (t % 5 == 2).astype(float)
    y = x * (g % 2 == 0)
    m = g != 1
    np.testing.assert_allclose(distance(t, x, y, 1, g), np.sqrt(4 / 5))
    np.testing.assert_allclose(distance(t[m], x[m], y[m], 1, g[m]), 0, atol=1e-12)
    np.testing.assert_allclose(distance(t, x, np.c_[y, x - y], 1, g), 0, atol=1e-12)

    # Simultaneously fit all signed baselines and nonnegative eclipse columns
    # in observation space. No centering, Gram reductions or shared cuts.
    rng = np.random.default_rng(6867)
    for i in range(96):
        n = rng.integers(18, 51)
        g = rng.integers(0, 7, size=n)
        t = 2450000 + g + rng.random(n)
        s = 1 + 2 * rng.random(n)
        x = rng.random(n)
        y = rng.random((n, 1 + i % 2))
        if i % 4 == 0:
            y = (y > 0.7).astype(float)
        if i % 5 == 0 and i % 2:
            y[:, 1] = y[:, 0]
        bad = i % 3
        best = np.inf
        for cut in combinations(np.unique(g), 2 * bad):
            m = ~np.isin(g, cut)
            intercept = (g[m, None] == np.unique(g[m])).astype(float)
            trend = np.c_[intercept, intercept * (t[m, None] - t[m][0])]
            design = np.c_[trend, -trend, y[m]] / s[m, None]
            response = x[m] / s[m]
            coeff = nnls(design, response)[0]
            best = min(best, np.linalg.norm(design @ coeff - response))
        np.testing.assert_allclose(distance(t, x, y, s, g, bad=bad), best, atol=1e-9, rtol=1e-9)
    print("Three alias checks and 96 direct fits passed.")


if __name__ == "__main__":
    _check()
