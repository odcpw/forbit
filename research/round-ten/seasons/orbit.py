"""Conditional ephemerides on one relative barycentric day axis. No catalogue or key."""

import numpy as np
from scipy.special import logsumexp, stdtr, stdtrit

D = 1560 / 86400
OFFSETS = np.linspace(-2.5, 2.5, 101)  # exposure units
WIDTHS = np.linspace(0.65, 1.55, 7)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def template(offsets, duration):
    """Cadence average of a symmetric trapezoid, ingress and egress 18% each."""
    w = (WIDTHS * duration)[:, None, None]
    delta = offsets - OFFSETS[:, None]
    ramp = 0.18 * w

    def cdf(x):
        q = (x + w / 2).clip(min=0)
        return (
            (q * q - (q - ramp).clip(min=0) ** 2)
            - (q - w + ramp).clip(min=0) ** 2
            + (q - w).clip(min=0) ** 2
        ) / (2 * ramp)

    return (cdf(delta + 0.5) - cdf(delta - 0.5)).reshape(-1, len(offsets))


def measure(x, y, width):
    """Marginal likelihood on center and width, conditional on a local dip."""
    a = template(x, width)
    x = x - x.mean()
    x /= np.linalg.norm(x)
    y = -(y - y.mean())
    y -= (y @ x) * x
    s = y @ y
    if not s:
        return None
    # Residual sums after removing the same intercept and slope from all profiles.
    norm = np.einsum("ij,ij->i", a, a) - len(x) * a.mean(axis=1) ** 2 - (a @ x) ** 2
    k = 1 / 32**2
    v = norm + k
    z = (a @ y) / np.sqrt(v * s)
    df = len(x) - 2
    u = 1 - z * z
    require(np.min(u) > 0, "invalid residual sum")
    log_bf = (
        -0.5 * np.log(v / k)
        - (df / 2) * np.log(u)
        + np.log(2 * stdtr(df, z * np.sqrt(df / u)))
    )
    support = logsumexp(log_bf)
    evidence = float(support - np.log(len(v)))
    if evidence < np.log(20):
        return None
    mass = np.exp(log_bf - support).reshape(len(WIDTHS), -1).sum(axis=0)
    mean = float(mass @ OFFSETS)
    variance = float(mass @ (OFFSETS - mean) ** 2 + (OFFSETS[1] - OFFSETS[0]) ** 2 / 12)
    return mean, variance, evidence


def events(t, y, clock, other, prior=None):
    """Recenter on the previous fit while storing offsets from the original proposal."""
    period, epoch, width = np.array(clock) / D
    p, e, w = np.array(other) / D
    time = t / D
    phase = time - e
    separate = abs(phase - p * np.rint(phase / p)) > w / 2 + 2
    cycle = np.rint((time - epoch) / period).astype(int)
    x = time - epoch - cycle * period
    edge = max(WIDTHS) * width / 2 + max(OFFSETS) + 0.5
    lo, hi = np.unique(cycle, return_index=True)
    for j, start, end in zip(lo, hi, np.r_[hi[1:], len(time)], strict=True):
        shift = 0.0
        if prior is not None:
            delta, radius = interval(prior, j)
            if radius > D * max(OFFSETS):
                continue
            shift = delta / D
        ix = slice(start, end)
        keep = separate[ix] & (abs(x[ix]) < edge + 6)
        dx = x[ix][keep]
        if np.sum(dx < -edge) < 3 or np.sum(dx > edge) < 3:
            continue
        center = dx[abs(dx) <= width / 2 + 1]
        if (
            len(center) < 2
            or center[0] > -width / 2
            or center[-1] < width / 2
            or np.max(np.diff(center)) > 1.1
        ):
            continue
        m = measure(dx, y[ix][keep], width)
        if m is not None:
            yield int(j), m[0] + shift, m[1], m[2]


def fit(rows):
    """Return correction, Student scale matrix and degrees of freedom, in exposures."""
    if len(rows) < 3:
        return None
    j, z, v, _ = np.asarray(rows).T
    a = np.column_stack([np.ones(len(j)), j]) / np.sqrt(v[:, None])
    b = z / np.sqrt(v)
    q, r = np.linalg.qr(a, mode="reduced")
    mu = np.linalg.solve(r, q.T @ b)
    resid = b - a @ mu
    df = len(j) + 2
    inv = np.linalg.inv(r)
    return mu, inv @ inv.T * ((2 + resid @ resid) / df), df


def interval(state, cycle=None, variance=0.0):
    """Median and 90% half width, in days. None denotes a period correction."""
    mu, scale, df = state
    a = np.array([0, 1] if cycle is None else [1, cycle])
    return D * (a @ mu), D * stdtrit(df, 0.95) * np.sqrt(a @ scale @ a + variance)
