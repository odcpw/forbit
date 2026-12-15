"""Fixed and propagated secondary clocks with identical sector and alias treatment."""

import hashlib

import numpy as np
from scipy.special import log_ndtr, logsumexp, ndtri

D = 13 * 120 / 86400
SIGMA = 1e-4
DEPTH = 0.01


def corrupt(tag, clock):
    # Hash only the opaque ID, independently of the supplied periods and fluxes.
    raw = hashlib.sha256(("period-noise/" + tag).encode()).digest()
    u = (int.from_bytes(raw[:6], "big") + 0.5) / 2**48
    p, e, w = clock
    return p * np.exp(SIGMA * ndtri(u)), e, w


def candidates(clock, span):
    """Joint errors are common across visits. The two 2P phases get equal weight."""
    p, e, w = clock
    half = max(5, int(np.ceil(4 * SIGMA * span / (0.5 * D))))
    z = np.arange(-half, half + 1) * 4 / half
    weight = -0.5 * z * z
    delta = np.tile(np.array([-np.sqrt(0.6), 0, np.sqrt(0.6)]), len(z))
    lp = np.repeat(weight, 3) + np.tile(np.log([5 / 18, 8 / 18, 5 / 18]), len(z))
    lp -= logsumexp(lp)
    q = p * np.exp(SIGMA * np.repeat(z, 3))
    h = e + delta * 0.25 * D
    return (
        np.concatenate([q, q / 2, 2 * q, 2 * q]),
        np.concatenate([h, h, h, h + q]),
        w,
        lp,
    )


def project(t, signals):
    """Project each input onto the orthogonal complement of local affine trends."""
    starts = np.r_[0, 1 + np.flatnonzero(np.diff(np.floor((t - t[0]) / 2)))]
    lengths = np.diff(np.r_[starts, len(t)])
    labels = np.repeat(np.arange(len(starts)), lengths)
    den = np.repeat(lengths, lengths)

    def sums(x):
        return np.add.reduceat(x, starts, axis=-1)

    x = t - (sums(t) / lengths)[labels]
    x /= np.sqrt(np.maximum(sums(x * x)[labels], 1e-10))
    return (
        signals - sums(signals)[..., labels] / den - sums(signals * x)[..., labels] * x
    )


def sufficient(t, y, p, h, w):
    """Depth precision and score in one sector for every shared clock proposal."""
    # y has one row per scene. Filtering, noise estimation and scores are row-wise.
    demeaned = project(t, -y)
    scatter = np.maximum(
        1e-6,
        np.median(np.abs(demeaned - np.median(demeaned, axis=1, keepdims=True)), axis=1)
        / 0.67449,
    )
    xx = []
    xy = []
    for i in range(0, len(p), 128):
        periods = p[i : i + 128, None]
        v = t - h[i : i + 128, None]
        r = np.abs(v - periods * np.rint(v / periods))
        # An exposure-integrated box, independent of the injected trapezoid.
        box = np.clip((0.5 * (w + D) - r) / D, 0, 1)
        x = project(t, box)
        xx.append(np.einsum("ij,ij->i", x, x))
        xy.append(demeaned @ x.T)
    return np.concatenate(xx)[None, :] / scatter[:, None] ** 2, np.concatenate(
        xy, axis=1
    ) / scatter[:, None] ** 2


def log_ratio(a, b):
    k = a + 1 / DEPTH**2
    z = b / np.sqrt(k)
    return -0.5 * np.log1p(DEPTH**2 * a) + 0.5 * z * z + np.log(2) + log_ndtr(z)


def scores(rows, lp):
    g = rows.reshape(len(rows), 4, len(lp))

    def fold(val):
        return np.column_stack(
            (val[:, :2], np.logaddexp(val[:, 2], val[:, 3]) - np.log(2))
        )

    fixed = fold(g[:, :, len(lp) // 2])
    integrated = fold(logsumexp(g + lp, axis=-1))
    return np.stack([fixed, integrated])


def compare(t, y, n, primary, clock):
    """Each decision requires support from new data and comparisons to all rivals."""
    p, h, w, lp = candidates(clock, t[-1])
    period, epoch, width = primary
    good = (
        np.abs((t - epoch + 0.5 * period) % period - 0.5 * period) > width / 2 + 2 * D
    )

    def block(part, delay=0):
        mask = good[part]
        return sufficient(t[part][mask], y[:, part][:, mask], p, h + delay, w)

    a, b = block(slice(None, n))
    c, d = block(slice(n, None))
    initial = scores(log_ratio(a, b), lp)
    likelihood = log_ratio(a + c, b + d)
    averaged = [likelihood + np.log(0.5)]
    for delay in (-D, D):
        cs, ds = block(slice(n, None), delay)
        averaged.append(log_ratio(a + cs, b + ds) + np.log(0.25))
    # Independent late-sector timing offsets, integrated on likelihood scale.
    combined = np.concatenate(
        [scores(likelihood, lp), scores(logsumexp(averaged, axis=0), lp)[1:]]
    )
    initial = initial[[0, 1, 1]]
    # 1, 2 and 3 index the nominal, half and doubled predictions.
    winning = np.argmax(combined, axis=-1)
    support = np.take_along_axis(combined - initial, winning[..., None], axis=-1)[
        ..., 0
    ]
    ranked = np.sort(combined, axis=-1)
    margin = ranked[..., -1] - np.maximum(0, ranked[..., -2])
    # A strong late-only dip can dominate the joint score. Require an early signal too.
    earlier = np.take_along_axis(initial, winning[..., None], axis=-1)[..., 0]
    return np.where((earlier >= 5) & (support >= 5) & (margin >= 5), winning + 1, 0)
