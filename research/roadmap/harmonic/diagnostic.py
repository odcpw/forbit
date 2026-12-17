"""Do the skipped eclipses explain the observed long-period dips?"""

from dataclasses import dataclass

import numpy as np


@dataclass
class Contrast:
    depth: float
    error: float
    events: int
    quarters: int

    @property
    def score(self):
        return self.depth / self.error


class Window:
    """Local event-minus-continuum contrasts. Time in days, positive depths in ppm."""

    def __init__(self, t, depth, q, width):
        self.t, self.q, self.w = t, q, width
        self.flux = np.r_[0.0, np.cumsum(depth)]
        self.time = np.r_[0.0, np.cumsum(t)]
        diff = np.diff(depth)[np.diff(t) < 0.021]
        self.noise = max(
            1.0, 1.4826 * np.median(abs(diff - np.median(diff))) / np.sqrt(2)
        )

    def measure(self, h):
        # Keep both sides of a local line fit. Same support for all three boxes.
        left, lo, a, b, hi, right = (
            np.searchsorted(self.t, h + x * self.w)
            for x in [-1.5, -0.6, -0.45, 0.45, 0.6, 1.5]
        )
        minimum = max(2, int(np.ceil(0.6 * self.w / 0.0204336)))
        ok = np.minimum.reduce([lo - left, b - a, right - hi]) >= minimum
        ok &= self.q[left.clip(max=len(self.t) - 1)] == self.q[(right - 1).clip(min=0)]
        left, lo, a, b, hi, right = [j[ok] for j in (left, lo, a, b, hi, right)]

        def contrast(x):
            lower = (x[lo] - x[left]) / (lo - left)
            core = (x[b] - x[a]) / (b - a)
            upper = (x[right] - x[hi]) / (right - hi)
            return lower, core, upper

        l, m, r = contrast(self.time)
        w = (m - l) / (r - l)
        l, m, r = contrast(self.flux)
        d = m - l * (1 - w) - r * w
        e = self.noise * np.sqrt(
            1 / (b - a) + (1 - w) ** 2 / (lo - left) + w**2 / (right - hi)
        )
        return ok, d, e, self.q[a]

    def summarize(self, d, e, q):
        if len(d) < 2 or len(np.unique(q)) < 2:
            return None
        mid = np.median(d)
        scatter = max(1.4826 * np.median(abs(d - mid)), np.median(e))
        return Contrast(
            float(mid),
            float(1.2534 * scatter / np.sqrt(len(d))),
            len(d),
            len(np.unique(q)),
        )

    def estimate(self, h):
        return self.summarize(*self.measure(h)[1:])

    def between(self, p, epoch, ratios):
        # Only intermediate centres count. Integer multiples of P are anchors.
        groups = []
        for n in ratios:
            j = np.arange(
                np.ceil((self.t[0] - epoch) * n / p),
                np.floor((self.t[-1] - epoch) * n / p) + 1,
                dtype=int,
            )
            groups.append(epoch + (p / n) * j[j % n != 0])
        mask, d, e, q = self.measure(np.concatenate(groups))
        ends = np.cumsum([len(h) for h in groups])
        for n, lo, hi in zip(ratios, np.r_[0, ends[:-1]], ends, strict=True):
            num = int(mask[lo:hi].sum())
            if num:
                start = int(mask[:lo].sum())
                keep = slice(start, start + num)
                s = self.summarize(d[keep], e[keep], q[keep])
                if s and s.events >= 4:
                    yield n, s


def compare(anchor, other):
    """Practical equivalence requires evidence on both sides of a depth band."""
    offset = anchor.depth - other.depth
    room = min(
        (anchor.depth - r * other.depth)
        * sign
        / np.hypot(anchor.error, r * other.error)
        for r, sign in [(0.75, 1), (1.25, -1)]
    )
    return [
        anchor.events,
        other.events,
        anchor.quarters,
        other.quarters,
        round(anchor.score, 5),
        round(other.score, 5),
        round(float(room), 5),
        round(float(offset / np.hypot(anchor.error, other.error)), 5),
    ]


def diagnose(t, depth, q, p, epoch, width):
    """One track, no identity, truth multiplier or intervention type."""
    if not (
        p > 0
        and width > 0
        and np.all(np.diff(t) > 0)
        and np.isfinite(t + depth + q).all()
    ):
        raise ValueError("invalid observation")
    early = q <= 11
    if min(sum(early), sum(~early)) < 3000:
        return None
    ratios = [j for j in range(2, 65) if p / j >= 4 * width]
    if not ratios:
        return None
    train, test = (Window(t[k], depth[k], q[k], width) for k in [early, ~early])
    # Pick once, using only early intervening windows. Retain the strongest
    # positive robust score, even if it ultimately fails the evidence rule.
    fit = max(train.between(p, epoch, ratios), key=lambda r: r[1].score, default=None)
    if fit is None:
        return None
    n, prior = fit
    later = next(test.between(p, epoch, [n]), None)
    if later is None:
        return None

    def anchors(window):
        nums = np.arange(
            np.ceil((window.t[0] - epoch) / p), np.floor((window.t[-1] - epoch) / p) + 1
        )
        return window.estimate(epoch + nums * p)

    a, b = anchors(train), anchors(test)
    if a is None or b is None:
        return None
    return [n, compare(a, prior), compare(b, later[1])]


def decision(v):
    if v is None:
        return "coverage"
    _, a, b = v
    if min(a[4], b[4]) < 4:
        return "anchor weak"
    if min(a[5], b[5]) < 6:
        return "intermediate weak"
    if min(a[6], b[6]) >= 2:
        return "repeat"
    if min(a[7], b[7]) >= 3:
        return "extra"
    return "unresolved"
