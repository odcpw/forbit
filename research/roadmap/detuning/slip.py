"""Check for a second, slightly detuned pulse train outside all incumbent windows.

All parameter selection uses early, disjoint observations. Only an ambiguity
flag can change. See Slip.md for selection effects, coverage and limitations.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

sys.path.append(str(Path(__file__).resolve().parents[1] / "joint17"))
import model

CADENCE = model.CADENCE


def _disjoint(t, trial, n):
    p, h, d = trial["period"], trial["epoch"], trial["duration"] * 24 / 24
    x = t - h
    return abs((x - np.rint(x / (p / n)) * (p / n)) / d) >= 1.7


def _peaks(t, y, q, noise):
    """Robust, gapped three-box contrasts. Only nominations use binned times."""
    value = np.zeros(len(t))
    prefix = np.r_[0.0, y.cumsum()]
    for width in (3, 5, 7):
        w = 3 * width
        a = np.flatnonzero(
            (q[w - 1 :] == q[: 1 - w])
            & (t[w - 1 :] - t[: 1 - w] < (w - 0.6 + width) * CADENCE)
        )
        if len(a) < 30:
            continue
        loss = (
            3 * (prefix[a + 2 * width] - prefix[a + width])
            - (prefix[a + w] - prefix[a])
        ) / (2 * width)
        s = max(noise * np.sqrt(1.5 / width), model._mad(loss))
        j = a + w // 2
        value[j] = np.maximum(value[j], (loss - np.median(loss)) / s)
    pick = find_peaks(value, height=2.5, distance=5)[0]
    if len(pick) > 256:
        pick = np.sort(pick[np.argsort(-value[pick], kind="stable")[:256]])
    return t[pick], np.minimum(12.0, value[pick])


def _proposal(t, v, trial, n, mid, span):
    """Vote over divisors, phase and end-to-end drift of a rival clock."""
    if len(t) < 6:
        return None
    p, h, d = trial["period"], trial["epoch"], trial["duration"]
    divisors = np.array(
        [
            m
            for m in range(2, 129)
            if n % m and m % n and p / m >= max(20 * CADENCE, 1.8 * d)
        ]
    )
    if not len(divisors):
        return None
    r = t - h
    dr = r - np.rint(np.outer(divisors, r) / p) * (p / divisors)[:, None]
    # Independent variable is the nominal event date, not a noisy peak time.
    x = (t - mid - dr) / span
    radius = int(np.ceil(0.8 * d / CADENCE)) + 1
    b = np.arange(-round(1.5 * d / CADENCE), round(1.5 * d / CADENCE) + 1) * CADENCE
    bins = 2 * radius + 1
    stride = np.arange(len(divisors))[:, None] * bins
    weights = np.broadcast_to(v, dr.shape)
    costs = []
    expected = v.sum() * 2 * CADENCE / p * divisors[:, None]
    for rate in b:
        obs = np.rint((dr - rate * x) / CADENCE).astype(int) + radius
        valid = (obs >= 0) & (obs < bins)
        z = np.bincount(
            (obs + stride)[valid],
            weights=weights[valid],
            minlength=len(divisors) * bins,
        ).reshape(-1, bins)
        smooth = z[:, 1:-1] + 0.5 * (z[:, :-2] + z[:, 2:])
        # Discount frequent chance intersections at short periods. Only a ranking.
        costs.append(
            smooth * np.log(np.maximum(smooth / expected, 1.0))
            - np.maximum(smooth - expected, 0.0)
        )
    costs = np.stack(costs)
    rate_index, i, j = np.unravel_index(np.argmax(costs), costs.shape)
    phase = (j + 1 - radius) * CADENCE
    good = abs(dr[i] - phase - b[rate_index] * x[i]) <= 1.5 * CADENCE
    if good.sum() < 6 or np.ptp(x[i, good]) < 0.4:
        return None
    design = np.column_stack((np.ones(good.sum()), x[i, good]))
    weight = v[good]
    offset, drift = np.linalg.lstsq(
        design * weight[:, None], dr[i, good] * weight, rcond=None
    )[0]
    return (
        int(divisors[i]),
        h + offset + drift * (h - mid) / span,
        p / divisors[i] * (1 + drift / span),
    )


class _Sample:
    """Quadratic projection, one independent baseline per covered event."""

    def __init__(self, t, y, q, h, step, noise):
        j = np.rint((t - h) / step)
        x = t - h - j * step
        use = abs(x) < 8 * CADENCE
        x, y, q = x[use], y[use], q[use]
        cycles, first, idx = np.unique(j[use], return_index=True, return_inverse=True)
        ok = np.bincount(idx, weights=x < -2 * CADENCE) >= 2
        ok &= np.bincount(idx, weights=x > 2 * CADENCE) >= 2
        ok &= np.bincount(idx, weights=abs(x) < 1.7 * CADENCE) >= 2
        ok &= np.bincount(idx, weights=q != q[first[idx]]) == 0
        self.q = q[first[ok]]
        self.j = cycles[ok]
        self.idx = np.cumsum(ok)[idx[ok[idx]]] - 1
        self.x = x[ok[idx]]
        self.noise = noise
        self.y = None
        if ok.sum() < 3:
            return
        self.orth = []
        for u in (np.ones(len(self.x)), self.x, self.x**2):
            vec = self.remove(u)
            self.orth.append(vec / np.sqrt(self.sum(vec**2))[self.idx])
        self.y = self.remove(y[ok[idx]])

    def sum(self, u):
        return np.bincount(self.idx, weights=u)

    def remove(self, u):
        for b in self.orth:
            u = u - b * self.sum(b * u)[self.idx]
        return u

    def refine(self, w):
        """One timing step with the depth direction projected out of the derivative."""
        profile, tangent = model._profile(self.x / w, CADENCE / w, 1.0, 0.25)
        u = self.remove(profile)
        h = self.remove(-tangent / w)
        energy = self.sum(u * u)
        g = h - u * (self.sum(h * u) / np.maximum(energy, 1e-12))[self.idx]
        dd = self.sum(g * g)
        a = self.sum(u * self.y) / np.maximum(energy, 1e-12)
        use = (
            (energy > 0.15)
            & (dd * w * w > 0.5)
            & (a * np.sqrt(energy) >= 3 * self.noise)
        )
        if use.sum() < 6:
            return
        timing = self.sum(g * self.y)[use] / (a[use] * dd[use])
        se = np.maximum(model._mad(timing), self.noise / (a[use] * np.sqrt(dd[use])))
        weights = (
            np.sqrt(np.minimum(1.0, 2.5 * se / np.maximum(abs(timing), 1e-12))) / se
        )
        design = np.column_stack((np.ones(use.sum()), self.j[use]))
        shift = np.linalg.lstsq(
            design * weights[:, None], timing * weights, rcond=None
        )[0]
        if max(abs(design @ shift)) > CADENCE:
            return
        return shift

    def measure(self, w):
        if self.y is None:
            return None
        profile = model._profile(self.x / w, CADENCE / w, 1.0, 0.25)[0]
        u = self.remove(profile)
        energy = self.sum(u * u)
        corr = self.sum(u * self.y)
        ok = energy > 0.15
        if ok.sum() < 3:
            return None
        a = corr[ok] / energy[ok]
        q = self.q[ok]
        med = np.median(a)
        err = max(model._mad(a), self.noise * np.median(1 / np.sqrt(energy[ok])))
        z = med * np.sqrt(2 * len(a) / np.pi) / err
        score = np.median(corr[ok] / np.sqrt(energy[ok]))
        return score, med, z, a, q


def _training(t, y, q, trial, n):
    noise = model._noise(t, y, q)
    if noise is None:
        return
    peaks, v = _peaks(t, y, q, noise)
    solution = _proposal(peaks, v, trial, n, (t[-1] + t[0]) / 2, np.ptp(t))
    if not solution:
        return
    m, h, step = solution
    if step <= 16 * CADENCE:
        return
    d = _Sample(t, y, q, h, step, noise)
    if d.y is None:
        return
    best = None
    for w in np.arange(2.0, 9.1, 0.5) * CADENCE:
        a = d.measure(w)
        if a is not None and (best is None or best[1][0] < a[0]):
            best = w, a
    if not best:
        return
    w, a = best
    if not _support(a, 8, 4, 8.0):
        return
    shift = d.refine(w)
    if shift is None:
        return
    h, step = h + shift[0], step + shift[1]
    if step <= 16 * CADENCE:
        return
    a = _Sample(t, y, q, h, step, noise).measure(w)
    return m, h, step, w, a


def _support(measured, events, quarters, threshold):
    if measured is None:
        return False
    _, amp, z, depths, labels = measured
    return (
        len(depths) >= events
        and z >= threshold
        and np.unique(labels).size >= quarters
        and (depths > 0).mean() >= 0.75
        and all(np.median(depths[labels != g]) >= 0.5 * amp for g in np.unique(labels))
    )


def assess(t, depth, q, trial, fit, rivals):
    """Test one early nomination. No fallback or re-selection on late scores."""
    # The incumbent was preselected. Other diagnostics cannot steer this check.
    del rivals
    n = fit["n"]
    safe = _disjoint(t, trial, n)
    out = {"hold": False, "trained": False, "replicated": False}
    early = q <= 11
    train = safe & early
    proposal = _training(t[train], depth[train], q[train], trial, n)
    if not proposal:
        return out
    m, h, step, w, a = proposal
    if not _support(a, 8, 4, 8.0):
        return out
    amp = a[1]
    lower = amp * (1 - 2 / a[2])
    out.update(
        trained=True,
        divisor=m,
        width=float(w / trial["duration"]),
        slip=float((trial["period"] - step * m) / w),
        early=float(a[2]),
        early_events=len(a[3]),
    )
    test = safe & ~early
    noise = model._noise(t[test], depth[test], q[test])
    if noise is None:
        return out
    b = _Sample(t[test], depth[test], q[test], h, step, noise).measure(w)
    if b:
        out.update(late=float(b[2]), late_events=len(b[3]), ratio=float(b[1] / amp))
    if not (
        _support(b, 4, 2, 4.0)
        and 0.6 <= b[1] / amp <= 1.6
        and (b[3] > amp / 2).mean() >= 2 / 3
    ):
        return out
    out["replicated"] = True
    # Only now predict at anchors. Keep the incumbent geometry fixed, refit
    # nuisance coefficients and robust weights after conservative subtraction.
    x = (t - h) - np.rint((t - h) / step) * step
    pulse = lower * model._profile(x / w, CADENCE / w, 1.0, 0.25)[0]
    epoch = trial["epoch"]
    period = trial["period"]
    width = trial["duration"] * 24 / 24
    anchor = np.rint((t - epoch) / (period / n)) % n == 0
    blocks, fractions, direct = [], [], []
    for label, use in (("early", early), ("late", ~early)):
        noise = model._noise(t[use], depth[use], q[use])
        original = fit[label]["extra"]
        if noise is None or original <= 0:
            return out
        # Compare full subtraction to subtracting at anchor events alone.
        # The latter leaves every reference measurement untouched.
        for anchor_only, term in (
            (True, pulse[use] * anchor[use]),
            (False, pulse[use]),
        ):
            sc = model.Events(
                t[use], depth[use] - term, q[use], period, epoch, width, n
            )
            block = sc.fit(fit["shape"], noise)
            if block is None:
                return out
            if anchor_only:
                direct.append(float(1 - block["extra"] / original))
            else:
                blocks.append(block)
                fractions.append(float(block["extra"] / original))
    z = [float(b["z"]) for b in blocks]
    limit = sum(b["timing_bound"] / b["sigma"] for b in blocks)
    support = min(z) >= 3 or (
        min(z) >= 1.25 and sum(z) >= 3.5 * np.sqrt(2) and sum(z) > limit
    )
    out.update(
        anchor_share=direct,
        retained=fractions,
        z=z,
        limit=float(limit / np.sqrt(2)),
        support=bool(support),
        hold=bool(
            min(direct) >= 0.25 and max(map(abs, fractions)) < 0.5 and not support
        ),
    )
    return out
