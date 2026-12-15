"""Conditional competition on a later sector, with no later period or phase search."""

import numpy as np
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter
from scipy.special import logsumexp

D = 1560 / 86400
RIDGE = 1 / 32**2
LIMIT = np.log(20)
DRIFT = np.repeat(np.linspace(-1.5, 1.5, 5), 3)
PHASE = np.tile([-0.5, 0, 0.5], 5)


def _cloud(t, clock):
    p, h, w = clock
    center = h + p * round(((t[0] + t[-1]) / 2 - h) / p)
    return np.column_stack(
        [p * (1 + D * DRIFT / np.ptp(t)), center + D * PHASE, np.full_like(PHASE, w)]
    )


def _secondary(t, residual, clock):
    # A rival secondary at any phase, folded at the candidate's own period.
    p, h, w = clock
    keep = np.abs(t - h - p * np.rint((t - h) / p)) > w / 2 + D
    widths = np.array([2, 4, 6, 9, 14]) * D
    widths = widths[widths < p / 2]
    if keep.sum() < 20 or not len(widths):
        return p, h + p / 2, w
    result = BoxLeastSquares(t[keep], residual[keep]).power(
        np.array([p]), widths, method="fast", oversample=8
    )
    return p, float(result.transit_time[0]), float(result.duration[0])


def _shape(offset, width):
    # Integrate a trapezoid analytically only where an exposure intersects the dip.
    x = np.abs(offset)
    i, j = np.nonzero(x < (width[:, None] + D) / 2)
    w, s = width[i], x[i, j]
    ramp = 0.18 * w

    def integral(u):
        z = np.maximum(0, w / 2 - np.abs(u))
        return np.sign(u) * (
            w / 2 - ramp / 2 - np.where(z >= ramp, z - ramp / 2, z * z / (2 * ramp))
        )

    out = np.zeros_like(x)
    out[i, j] = (integral(s + D / 2) - integral(s - D / 2)) / D
    return out


def _bases(t, banks):
    p, h, width = np.vstack(banks).T
    delta = t - h[:, None]
    cycle = np.rint(delta / p[:, None])
    offset = delta - p[:, None] * cycle
    profiles = _shape(offset, width)
    m = 2 * len(DRIFT)
    transit = profiles[:m]
    half = transit + _shape(p[:m, None] / 2 - np.abs(offset[:m]), width[:m])
    odd = transit * (cycle[:m].astype(int) % 2)
    # One Fourier basis per distinct period. Reference phase does not affect its span.
    angle = 2 * np.pi * t / p[:m:3, None]
    waves = np.stack(
        [np.cos(angle), np.sin(angle), np.cos(2 * angle), np.sin(2 * angle)], axis=1
    )
    return np.vstack([profiles, half, odd, transit - odd, waves.reshape(-1, len(t))])


def _contrasts(t, rows):
    # Train and future are whitened and projected separately, even at adjacent times.
    edges = (np.diff(np.floor(t / 1.5)) != 0) | (np.diff(t) > 0.15)
    start = np.r_[0, np.flatnonzero(edges) + 1]
    label = np.repeat(np.arange(len(start)), np.diff(np.r_[start, len(t)]))
    rho = np.r_[0.0, np.exp(-np.diff(t) / 0.03)]
    rho[start] = 0.0
    w = 1 / np.sqrt(1 - rho**2)

    def blocksum(x):
        return np.add.reduceat(x, start, axis=-1)

    def white(x):
        a = x.copy()
        a[..., 1:] -= rho[1:] * x[..., :-1]
        return w * a

    u = w * (1 - rho)
    u /= np.sqrt(blocksum(u * u))[label]
    v = white(t % 1.5)
    v -= u * blocksum(u * v)[label]
    norm = np.sqrt(blocksum(v * v))
    v /= np.where(norm > 1e-8, norm, np.inf)[label]
    x = white(rows)
    a, b = blocksum(u * x), blocksum(v * x)
    return x @ x.T - a @ a.T - b @ b.T, len(t) - len(start) - int((norm > 1e-8).sum())


def _evidence(g, n, cols, future=None, late=None):
    """Relative to no signal, integrating signed depths and common scatter exactly."""
    x = g[cols[:, :, None], cols[:, None, :]]
    c = g[cols, 0]
    q0 = g[0, 0] + 2e-6
    if future is not None:
        x += future[late[:, :, None], late[:, None, :]]
        c += future[late, 0]
        q0 += future[0, 0]
    precision = x + RIDGE * np.eye(cols.shape[1])
    mu = np.linalg.solve(precision, c[..., None])[..., 0]
    gain = (mu * c).sum(axis=1)
    penalty = np.linalg.slogdet(precision / RIDGE)[1]
    ll = -(2 + n / 2) * np.log1p(-gain / q0) - 0.5 * penalty
    return ll, mu


def _families():
    # Row 0 is the observation and template rows start at 1.
    m = len(DRIFT)
    a, b, sa, sb, ha, hb, oa, ob, ea, eb = np.arange(1, 10 * m + 1).reshape(10, m)
    wave = np.arange(1 + 10 * m, 1 + 10 * m + 8 * m // 3).reshape(2, m // 3, 4)

    def cross(left, right):
        return np.column_stack(
            [np.repeat(left, len(right), axis=0), np.tile(right, (len(left), 1))]
        )

    i, j = np.nonzero(DRIFT[:, None] == DRIFT)
    return {
        "pair": cross(a[:, None], b[:, None]),
        "single_a": a[:, None],
        "single_b": b[:, None],
        "eclipse_a": np.column_stack([a[i], sa[j]]),
        "eclipse_b": np.column_stack([b[i], sb[j]]),
        "half_a": ha[:, None],
        "half_b": hb[:, None],
        "alternating_a": np.column_stack([oa, ea]),
        "alternating_b": np.column_stack([ob, eb]),
        "wave_a": cross(b[:, None], wave[0]),
        "wave_b": cross(a[:, None], wave[1]),
    }


FAMILIES = _families()


def _once(t, y, g, n, banks, bases, omit):
    """One chance coincidence with any observed conjunction, uniformly mixed."""
    m = len(DRIFT)
    p, h, _ = banks[omit].T
    x = bases[omit * m : (omit + 1) * m]
    other = bases[(1 - omit) * m : (2 - omit) * m]
    i, j = np.nonzero(x)
    cycles = np.rint((t[j] - h[i]) / p[i]).astype(int)
    # If no event is observable for some timing node, give it a single zero column.
    missing = np.flatnonzero(~x.any(axis=1))
    keys = np.column_stack(
        [np.r_[i, missing], np.r_[cycles, np.zeros(len(missing), int)]]
    )
    unique, idx = np.unique(keys, axis=0, return_inverse=True)
    variant = unique[:, 0]
    pulses = np.zeros((len(variant), len(t)))
    pulses[idx[: len(i)], j] = x[i, j]
    f, k = _contrasts(t, np.vstack([-y, other, pulses]))
    pulse, kept = np.indices((len(variant), m)).reshape(2, -1)
    cols = np.column_stack([1 + omit * m + variant[pulse], 1 + (1 - omit) * m + kept])
    late = np.column_stack([1 + m + pulse, 1 + kept])
    score, _ = _evidence(g, n + k, cols, f, late)
    return logsumexp(score - np.log(np.bincount(variant)[variant[pulse]]))


def _events(t, y, clock, other):
    # Do not turn a gap at conjunction into a quiet event.
    def timing(row):
        p, h, _ = row
        n = np.rint((t - h) / p)
        return (n - n.min()).astype(int), t - h - p * n

    cycle, x = timing(clock)
    gap = np.abs(timing(other)[1]) > other[2] / 2 + D
    half = clock[2] / 2

    def sample(mask):
        hit = mask & gap
        n = np.bincount(cycle, weights=hit)
        return n, np.bincount(cycle, weights=y * hit) / np.maximum(n, 1)

    k, center = sample(np.abs(x) < 0.8 * half)
    l, before = sample((x < -half - D) & (x > -3 * half - 2 * D))
    r, after = sample((x > half + D) & (x < 3 * half + 2 * D))
    good = (k > 0) & (l >= 2) & (r >= 2)
    return int((((before + after) / 2 > center) & good).sum())


def scores(train_t, train_y, test_t, test_y, clocks):
    """Return log predictive gains against noise and the training-only modal pair."""
    residual = train_y - median_filter(train_y, size=101, mode="nearest")
    secondary = [_secondary(train_t, residual, c) for c in clocks]
    banks = [_cloud(train_t, c) for c in [*clocks, *secondary]]

    g, n = _contrasts(train_t, np.vstack([-train_y, _bases(train_t, banks)]))
    future = _bases(test_t, banks)
    h, k = _contrasts(test_t, np.vstack([-test_y, future]))
    values = {"noise": 0.0}
    for name, cols in FAMILIES.items():
        early, mu = _evidence(g, n, cols)
        joint, _ = _evidence(g + h, n + k, cols)
        values[name] = float(logsumexp(joint) - logsumexp(early))
        if name == "pair":
            index = np.argmax(early)
            i, j = cols[index] - 1
            mode = np.array([banks[0][i], banks[1][j - len(DRIFT)]])
            positive = bool(np.all(mu[index] > 0))
            for omit, label in enumerate(("a", "b")):
                # Keep that component in training only. Its training fit and
                # residual scale are identical to the full pair's.
                late = h.copy()
                late[cols[:, omit], :] = 0.0
                late[:, cols[:, omit]] = 0.0
                alt, _ = _evidence(g + late, n + k, cols)
                values["lost_" + label] = float(logsumexp(alt) - logsumexp(early))
                values["once_" + label] = float(
                    _once(test_t, test_y, g, n, banks, future, omit) - logsumexp(early)
                )
    return values, mode, positive


def predict(train_t, train_y, test_t, test_y, clocks):
    """One forward decision on a proposed two-clock solution, in relative days."""
    t, y, u, v, c = (
        np.asarray(x, dtype=float) for x in (train_t, train_y, test_t, test_y, clocks)
    )
    if (
        len(t) < 20
        or len(u) < 20
        or t.shape != y.shape
        or u.shape != v.shape
        or c.shape != (2, 3)
        or not all(np.isfinite(a).all() for a in (t, y, u, v, c))
        or t[-1] >= u[0]
        or np.any(np.diff(t) <= 0)
        or np.any(np.diff(u) <= 0)
        or np.ptp(t) < 1.0
        or np.any(c[:, 2] <= 0)
        or np.any(c[:, 0] <= 2 * (c[:, 2] + D))
    ):
        return False
    result, mode, positive = scores(t, y, u, v, c)
    return bool(
        positive
        and np.isfinite(list(result.values())).all()
        and result["pair"] - max(s for name, s in result.items() if name != "pair")
        >= LIMIT
        and all(_events(u, v, mode[i], mode[1 - i]) >= 2 for i in (0, 1))
    )
