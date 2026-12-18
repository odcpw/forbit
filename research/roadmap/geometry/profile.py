"""Early two-to-one profile selection and independent late shoulder test."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint17"))
import model

CADENCE = model.CADENCE


def _windows(t, y, q, trial):
    """Rectangular eclipse windows. Padding and missing observations carry no weight."""
    p, h, d = (trial[k] for k in ("period", "epoch", "duration"))
    if len(t) < 10 or not (60 <= p <= 300 and 0.05 <= d <= 0.61 and np.isfinite(h)):
        return
    step = p / 2
    j = np.arange(
        np.ceil((t[0] - h) / step), np.floor((t[-1] - h) / step) + 1, dtype=int
    )
    center = h + j * step
    a, b = np.searchsorted(t, center - 3.2 * d), np.searchsorted(t, center + 3.2 * d)
    if len(j) < 6:
        return
    ix = np.arange((b - a).max())[None, :] + a[:, None]
    valid = ix < b[:, None]
    ix = ix.clip(max=len(t) - 1)
    x = (t[ix] - center[:, None]) / d
    ok = ((abs(x) < 0.54) & valid).sum(1) >= 3
    ok &= ((x < -1.8) & valid).sum(1) >= 3
    ok &= ((x > 1.8) & valid).sum(1) >= 3
    ok &= q[a] == q[(b - 1).clip(min=0)]
    if ok.sum() < 6:
        return
    x, keep, j, quarter = x[ok], valid[ok], j[ok], q[a[ok]]
    if min(np.unique(quarter[j % 2 == k]).size for k in range(2)) < 3:
        return
    x = x * keep
    z = y[ix[ok]] * keep
    delta = np.diff(z)[keep[:, 1:] & (np.diff(t[ix[ok]]) < 1.1 * CADENCE)]
    if not len(delta):
        return
    noise = model._mad(delta)
    if not np.isfinite(noise):
        return
    return x, z, keep, j / 2, quarter, max(1.0, noise / np.sqrt(2))


def _profile(train):
    """Robust matched filtering of the main eclipse over timing and width."""
    x, y, mask, j, _, noise = train
    ref = np.stack([mask, x], axis=2)
    basis = np.linalg.qr(ref)[0]
    y = y - np.einsum("eia,ea->ei", basis, np.einsum("eia,ei->ea", basis, y))
    even = j % 1 == 0
    near = (abs(x) < 0.54) & mask
    if (
        min(
            np.median((y * near).sum(1)[m] / np.sqrt(near.sum(1)[m]))
            for m in (even, ~even)
        )
        < 2.5 * noise
    ):
        return
    mid = np.mean(j)
    span = np.ptp(j)
    elapsed = (j - mid) / span

    def best(shifts, rates, widths):
        dh, dp, w = (u.ravel() for u in np.meshgrid(shifts, rates, widths))
        # Pre-select clock on a continuous trapezoid. Exact exposure averaging
        # is used for the subsequent baseline and shoulder fits.
        x0 = (
            x[None, :, :]
            - dh[:, None, None]
            - dp[:, None, None] * elapsed[None, :, None]
        )
        template = np.clip(2 - 4 * abs(x0) / w[:, None, None], 0, 1) * mask
        proj = np.einsum("eia,fei->fea", basis, template)
        power = (template * template).sum(2) - (proj * proj).sum(2)
        corr = np.einsum("fei,ei->fe", template, y) / np.sqrt(power.clip(min=0.1))
        # A deeper primary alone cannot determine the ephemeris.
        med = np.minimum(
            np.median(corr[:, even], axis=1), np.median(corr[:, ~even], axis=1)
        )
        i = np.argmax(med)
        return dh[i], dp[i], w[i]

    u, v, w = best(np.arange(-2, 3) * 0.18, np.arange(-1, 2) * 0.3, [0.7, 1, 1.3, 1.6])
    for scale in (0.4, 0.15):
        r = np.array([-1.0, 0.0, 1.0]) * scale
        u, v, w = best(u + 0.18 * r, v + 0.3 * r, w + 0.3 * r)
    return float(u - v * mid / span), float(v / span), float(w)


def _bank():
    return [
        (sign * offset, width)
        for offset in (0.55, 0.68, 0.81, 0.96, 1.15)
        for width in (0.36, 0.54, 0.75)
        for sign in (-1, 1)
    ]


def _scores(block, d, clock, bank, independent=None):
    x, y, mask, j, quarter, noise = block
    dh, dp, width = clock
    x = (x - dh - dp * j[:, None]) / width
    exp = CADENCE / (d * width)
    if independent is None:
        null = x
        size = 1.0
        ingress = 0.25
    else:
        # Let the two parities have different centers, widths and ingress.
        # The shoulder itself stays fixed relative to the common clock.
        parity, lag, factor, slope = independent
        match = ((j % 1 != 0) == parity)[:, None]
        null = x - match * lag
        size = np.where(match, factor, 1.0)
        ingress = np.where(match, slope, 0.25)
    main, dt = model._profile(null, exp, size, ingress)
    dw = (
        model._profile(null, exp, 1.05 * size, ingress)[0]
        - model._profile(null, exp, 0.95 * size, ingress)[0]
    ) / 0.1
    design = np.stack([mask, x, x**2, dt, dw, main], axis=2) * mask[:, :, None]
    # Leave each event its own background, timing and broadening residuals.
    U, s, V = np.linalg.svd(design, full_matrices=False)
    valid = s[:, -1] > 1.0e-6 * s[:, 0]
    coeff = np.einsum("eij,ei->ej", U, y) / np.maximum(1.0e-9, s)
    depth = (coeff * V[:, :, -1]).sum(1)
    par = j % 1 != 0
    for m in (par, ~par):
        good = m & valid
        if (
            len(np.unique(quarter[good])) < 3
            or np.median(depth[good]) < 2 * noise
            or (depth[good] > 0).mean() < 0.75
        ):
            return
    off, frac = np.array(bank).T
    g = (
        model._profile(
            x[:, None, :] - off[None, :, None], exp, frac[None, :, None], 0.25
        )[0]
        * mask[:, None, :]
    )
    proj = g @ U
    v = g - proj @ U.transpose(0, 2, 1)
    energy = (v * v).sum(2)
    fraction = energy / (g * g).sum(2).clip(min=1.0e-10)
    estimate = np.einsum("eij,ej->ei", v, y) / energy.clip(min=0.01)
    usable = valid[:, None] & (energy > 0.3) & (fraction > 0.2)
    return estimate, energy, fraction, usable, depth, noise, par, quarter


def _summary(scores, idx, parity):
    amp, energy, fraction, usable, depth, noise, par, q = scores
    m = usable[:, idx] & usable[:, idx ^ 1]
    anchor = m & (par == parity)
    other = m & (par != parity)
    if min(np.unique(q[mask]).size for mask in (anchor, other)) < 3:
        return
    peak = np.median(amp[anchor, idx])
    mirror = np.median(amp[anchor, idx ^ 1])
    floor = np.median(amp[other, idx])
    repeat = np.median(depth[m])
    if not repeat > 2 * noise:
        return
    values = amp[anchor, idx]
    err = np.maximum(
        model._mad(values), noise / np.sqrt(np.median(energy[anchor, idx]))
    )
    labels = q[anchor]
    groups = np.unique(labels)
    means = np.array([np.median(values[labels == k]) for k in groups])
    z = peak * np.sqrt(len(groups) * 2 / np.pi) / err
    effect = peak / repeat
    return {
        "z": float(z),
        "effect": float(effect),
        "mirror": float(mirror / repeat),
        "other": float(floor / repeat),
        "positive": float(np.mean(means > peak * 0.4)),
        "quarters": len(groups),
        "info": float(np.median(fraction[anchor, idx])),
    }


def _passes(a, cut):
    return (
        a["z"] >= cut
        and a["positive"] >= 0.7
        and 0.16 <= a["effect"] <= 1.1
        and max(a["other"], a["mirror"]) < 0.45 * a["effect"]
    )


def _interleaved(t, y, q, trial, clock, noise, main):
    """Look for a finer comb at cycles omitted from the fitted train."""
    d = trial["duration"]
    h = trial["epoch"] + d * clock[0]
    half = (trial["period"] + d * clock[1]) / 2
    w = d * clock[2]
    intervals = []
    for n in range(2, 33):
        step = half / n
        if step < 3.2 * w:
            break
        j = np.arange(
            np.ceil((t[0] - h) / step), np.floor((t[-1] - h) / step) + 1, dtype=int
        )
        intervals.append(h + j[j % n != 0] * step)
    if not intervals:
        return False
    centers = np.concatenate(intervals)
    a, b, c, d0, e, f = [
        np.searchsorted(t, centers + w * u) for u in (-1.4, -0.8, -0.33, 0.33, 0.8, 1.4)
    ]
    use = np.minimum.reduce([b - a, d0 - c, f - e]) >= 2
    use &= q[a] == q[(f - 1).clip(min=0)]
    ysum = np.r_[0.0, np.cumsum(y)]

    def mean(i, j):
        return (ysum[j] - ysum[i]) / np.maximum(1, j - i)

    delta = mean(c, d0) - 0.5 * (mean(a, b) + mean(e, f))
    first = 0
    for group in intervals:
        last = first + len(group)
        measured = delta[first:last][use[first:last]]
        first = last
        if (
            len(measured) >= 8
            and np.median(measured) >= max(0.25 * main, 2 * noise)
            and np.mean(measured > 0) >= 0.8
        ):
            return True
    return False


def _separate(block, d, clock, parity):
    """Fit the symmetric eclipse for this parity independently."""
    x, y, mask, j, _, _ = block
    take = (j % 1 != 0) == parity
    dh, dp, width = clock
    x = (x[take] - dh - dp * j[take, None]) / width
    y, mask = y[take], mask[take]
    basis = np.linalg.qr(np.stack([mask, x, x**2], axis=2) * mask[:, :, None])[0]
    y = y - np.einsum("eia,ea->ei", basis, np.einsum("eia,ei->ea", basis, y))

    def choice(offsets, widths, ingress):
        lag, size, slope = (
            u.reshape(-1, 1, 1) for u in np.meshgrid(offsets, widths, ingress)
        )
        h = model._profile(x[None] - lag, CADENCE / (width * d), size, slope)[0] * mask
        proj = np.einsum("eia,fei->fea", basis, h)
        power = (h * h).sum(2) - (proj * proj).sum(2)
        corr = np.einsum("fei,ei->fe", h, y) / np.sqrt(power.clip(min=0.1))
        i = np.argmax(np.median(corr, axis=1))
        return tuple(float(v[i, 0, 0]) for v in (lag, size, slope))

    lag, size, slope = choice(
        np.arange(-4, 5) * 0.1, [0.6, 0.8, 1.0, 1.25, 1.5, 1.8, 2.2], [0.16, 0.26, 0.4]
    )
    r = np.arange(-1, 2)
    return choice(lag + r * 0.04, size + r * 0.1, slope + r * 0.07)


def _recheck(block, d, clock, trained):
    parity = trained["parity"]
    off, scale = trained["offset"], trained["scale"]
    scores = _scores(
        block, d, clock, [(off, scale), (-off, scale)], (parity, *trained["separate"])
    )
    if scores is None:
        return
    return _summary(scores, 0, parity)


def _stable(summary):
    return (
        summary is not None
        and summary["effect"] >= 0.12
        and summary["z"] >= 2.5
        and summary["positive"] >= 0.65
    )


def train(t, depth, q, trial):
    """Choose a timing, pulse geometry and parity without late data."""
    empty = {"rank": None, "covered": False, "flag": False}
    use = slice(None, np.searchsorted(q, 11, side="right"))
    block = _windows(t[use], depth[use], q[use], trial)
    if block is None:
        return empty
    d = trial["duration"]
    clock = _profile(block)
    if clock is None:
        return empty
    bank = _bank()
    scores = _scores(block, d, clock, bank)
    if scores is None:
        return empty
    best = empty
    for i, (off, frac) in enumerate(bank):
        for parity in (0, 1):
            a = _summary(scores, i, parity)
            if a is None or not _passes(a, 4.5):
                continue
            if best["rank"] is None or a["z"] > best["rank"]:
                best = dict(
                    empty,
                    rank=a["z"],
                    parity=parity,
                    d_epoch=clock[0],
                    d_period=clock[1],
                    width=clock[2],
                    offset=off,
                    scale=frac,
                    early=a,
                )
    if best["rank"] is not None:
        main = np.median(scores[4][scores[3].any(axis=1)])
        if _interleaved(t[use], depth[use], q[use], trial, clock, block[-1], main):
            return empty
        best["separate"] = list(_separate(block, d, clock, best["parity"]))
        a = _recheck(block, d, clock, best)
        if not _stable(a):
            return empty
        best["early_separate"] = a
    return best


def test(t, depth, q, trial, trained):
    """Assess only the selected early parameters on independent quarters."""
    if trained["rank"] is None:
        return trained.copy()
    use = slice(np.searchsorted(q, 11, side="right"), None)
    block = _windows(t[use], depth[use], q[use], trial)
    if block is None:
        return trained.copy()
    clock = [trained[k] for k in ("d_epoch", "d_period", "width")]
    off, scale = trained["offset"], trained["scale"]
    scores = _scores(block, trial["duration"], clock, [(off, scale), (-off, scale)])
    if scores is None:
        return trained.copy()
    late = _summary(scores, 0, trained["parity"])
    if late is None:
        return trained.copy()
    ok = (
        _passes(late, 3.0) and 0.4 <= late["effect"] / trained["early"]["effect"] <= 2.5
    )
    b = _recheck(block, trial["duration"], clock, trained)
    return dict(
        trained,
        covered=b is not None,
        flag=bool(ok and _stable(b)),
        late=late,
        late_separate=b,
    )


def assess(t, depth, q, trial):
    return test(t, depth, q, trial, train(t, depth, q, trial))
