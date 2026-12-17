"""Joint short eclipse and excess-depth diagnostic for a proposed long clock.

No host identifiers, fitted short period or intervention labels enter diagnose.
Times are days, positive means dimmer, flux losses are in parts per million.
"""

import numpy as np

CADENCE = 0.0204336
SHAPES = [(s, r) for s in (0.9, 1.0, 1.1) for r in (0.12, 0.24, 0.36, 0.46)]


def _mad(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


def _noise(t, y, q):
    mask = (np.diff(t) < 1.1 * CADENCE) & (np.diff(q) == 0)
    if not np.any(mask):
        return None
    return max(1.0, _mad(np.diff(y)[mask]) / np.sqrt(2))


def _choose(t, y, q, p, epoch, width):
    """Find the repeated subcycle on early intervening windows only."""
    groups = []
    ratios = [n for n in range(2, 65) if p / n >= 4 * width]
    for n in ratios:
        step = p / n
        j = np.arange(
            np.ceil((t[0] - epoch) / step),
            np.floor((t[-1] - epoch) / step) + 1,
            dtype=int,
        )
        groups.append(epoch + step * j[j % n != 0])
    if not groups:
        return None
    centers = np.concatenate(groups)
    a, b, c, d, e, f = [
        np.searchsorted(t, centers + w * width)
        for w in (-1.6, -0.75, -0.45, 0.45, 0.75, 1.6)
    ]
    ok = np.minimum.reduce([b - a, d - c, f - e]) >= 2
    ok &= q[a.clip(max=len(t) - 1)] == q[(f - 1).clip(min=0)]
    integrated = np.r_[0.0, np.cumsum(y)]

    def mean(j, k):
        return (integrated[k] - integrated[j]) / np.maximum(k - j, 1)

    contrast = mean(c, d) - (mean(a, b) + mean(e, f)) / 2
    best = None
    best_score = -np.inf
    start = 0
    for n, g in zip(ratios, groups, strict=True):
        end = start + len(g)
        z = contrast[start:end][ok[start:end]]
        start = end
        if len(z) < 3:
            continue
        k = len(z) // 8
        trimmed = np.sort(z)[k : len(z) - k]
        score = np.mean(trimmed) * np.sqrt(len(z))
        if score > best_score:
            best, best_score = n, score
    return best


def _profile(x, exposure, scale, ingress):
    """Exact box average of a unit trapezoid and its time derivative."""
    a = scale / 2
    b = scale * ingress

    def at(z):
        u = abs(z)
        r = np.maximum(0.0, a - u)
        integral = np.where(u <= a - b, u, a - b / 2 - r * r / (2 * b))
        return np.sign(z) * integral, np.minimum(1.0, r / b)

    right, dr = at(x + exposure / 2)
    left, dl = at(x - exposure / 2)
    return (right - left) / exposure, (dr - dl) / exposure


class Events:
    """Disjoint events with an intercept and local slope per observed eclipse."""

    def __init__(self, t, y, q, p, epoch, width, n):
        self.exposure = CADENCE / width
        j = np.rint((t - epoch) / (p / n)).astype(int)
        x = (t - epoch - j * (p / n)) / width
        take = abs(x) < 1.7
        j, x, y, q = (a[take] for a in (j, x, y, q))
        cycles, first, idx = np.unique(j, return_index=True, return_inverse=True)
        ok = np.bincount(idx, weights=x < -0.8) >= 2
        ok &= np.bincount(idx, weights=x > 0.8) >= 2
        ok &= np.bincount(idx, weights=abs(x) < 0.45) >= 2
        ok &= np.bincount(idx, weights=q != q[first[idx]]) == 0
        self.anchor = cycles[ok] % n == 0
        self.day = (p / n) * cycles[ok]
        self.quarter = q[first[ok]]
        self.x = x[ok[idx]]
        self.idx = np.cumsum(ok)[idx[ok[idx]]] - 1
        self.count = np.bincount(self.idx)
        self.dx = self.x - self.mean(self.x)[self.idx]
        self.xx = self.total(self.dx**2)
        self.y = self.detrend(y[ok[idx]])

    def total(self, x):
        return np.bincount(self.idx, weights=x)

    def mean(self, x):
        return self.total(x) / self.count

    def detrend(self, x):
        slope = self.total(self.dx * x) / self.xx
        return x - self.mean(x)[self.idx] - self.dx * slope[self.idx]

    def shape(self):
        """Learn eclipse geometry from short-only cycles, without long times."""
        control = ~self.anchor[self.idx]

        def quality(shape):
            f, _ = _profile(self.x, self.exposure, *shape)
            h = self.detrend(f)[control]
            return np.sum(h * self.y[control]) / np.sqrt(max(1e-12, np.sum(h * h)))

        return max(SHAPES, key=quality)

    def timing_bound(self, shape, residual, amplitude):
        """One-sided support bound over independent event shifts of ±0.09 widths."""
        template, _ = _profile(self.x, self.exposure, *shape)
        signed = amplitude[self.idx] * residual
        peak = np.zeros_like(amplitude)
        # Each exposure-integrated template has Lipschitz derivative with
        # constant <= 2/(ramp*time_bin). Interpolation then errs by L h²/8.
        for shift in np.linspace(-0.09, 0.09, 19):
            shifted, _ = _profile(self.x - shift, self.exposure, *shape)
            peak = np.maximum(peak, self.total(signed * (shifted - template)))
        curvature = 2 / (shape[0] * shape[1] * self.exposure)
        return peak.sum() + np.sum(abs(signed)) * curvature * 0.01**2 / 8

    def fit(self, shape, noise):
        """Profile the time-varying short train and score an extra anchor loss."""
        h, hp = _profile(self.x, self.exposure, *shape)
        # The second pulse has one fixed shape independent of the hidden geometry.
        g, _ = _profile(self.x, self.exposure, 1.0, 0.20)
        tangent = self.detrend(hp)
        tt = self.total(tangent * tangent)

        def project(x):
            z = self.detrend(x)
            coef = np.divide(
                self.total(z * tangent), tt, out=np.zeros_like(tt), where=tt > 1e-12
            )
            return z - tangent * coef[self.idx]

        h, g, y = (project(x) for x in (h, g, self.y))
        hh, hg, gg, hy, gy = (
            self.total(x) for x in (h * h, h * g, g * g, h * y, g * y)
        )
        # Robust event weights, centered separately to protect genuine excess.
        ok = (hh > 0.3) & (gg > 0.3)
        keep = self.anchor & ok
        ref = ~self.anchor & ok
        if keep.sum() < 2 or ref.sum() < 3:
            return None
        weight = np.zeros(len(ok))
        support, train, medians, quarters = [], [], [], []
        for mask in (keep, ref):
            z = hy[mask] / hh[mask]
            mid = np.median(z)
            medians.append(mid)
            scale = max(noise, _mad(z) * np.sqrt(np.median(hh[mask])))
            distance = abs(z - mid) * np.sqrt(hh[mask]) / scale
            weight[mask] = np.minimum(1.0, 2.5 / np.maximum(distance, 1e-12)) / scale**2
            support.append(int(mask.sum()))
            quarters.append(len(np.unique(self.quarter[mask])))
            train.append(mid * np.sqrt(np.sum(hh[mask])) / scale)

        # Profile over a slow piecewise-linear depth drift.
        # Limit degrees of freedom when the reference train is sparse.
        span = np.ptp(self.day)
        segments = min(int(span / 90), int(ref.sum() // 3))
        if segments < 1:
            basis = np.ones((len(hh), 1))
        else:
            x = segments * (self.day - self.day.min()) / span
            basis = np.maximum(0.0, 1.0 - abs(x[:, None] - np.arange(segments + 1)))

        # Schur complement with a shared depth curve and an anchor-only signal.
        hg, gg, gy = (x * self.anchor for x in (hg, gg, gy))
        inverse = np.linalg.pinv(
            (basis.T * (weight * hh)) @ basis, rcond=1e-10, hermitian=True
        )
        rho = basis @ (inverse @ (basis.T @ (weight * hg)))
        G = weight @ gg
        info = G - weight @ (rho * hg)
        if info <= 1e-8 * G:
            return None
        extra = weight @ (gy - rho * hy) / info
        base = basis @ (inverse @ (basis.T @ (weight * (hy - hg * extra))))
        # Leave correlated scores in one quarter together when estimating error.
        error = gy - hg * base - gg * extra - rho * (hy - hh * base - hg * extra)
        loss = weight * (gg - 2 * rho * hg + rho**2 * hh) / info
        _, ids = np.unique(self.quarter[ok], return_inverse=True)
        if min(quarters) < 2:
            return None
        block = np.bincount(ids, weights=(weight * error)[ok])
        leverage = np.bincount(ids, weights=loss[ok])
        inflation = max(1.0, np.sum(block**2 / np.maximum(0.1, 1 - leverage)) / info)
        se = np.sqrt(inflation / info)
        residual = self.anchor[self.idx] * g - rho[self.idx] * h
        bound = self.timing_bound(shape, residual, base * weight / info)

        return {
            "events": support,
            "quarters": quarters,
            "baseline": float(np.median(base[ref])),
            "retained": float(info / G),
            "information": float(info),
            "timing_bound": float(bound),
            "comparable": bool(0.35 * medians[0] <= medians[1] <= 1.8 * medians[0]),
            "consistency": float(np.mean(hy[ref] / hh[ref] > 0.25 * medians[0])),
            "extra": float(extra),
            "sigma": float(se),
            "anchor": float(train[0]),
            "between": float(train[1]),
            "z": float(extra / se),
        }


def diagnose(t, depth, q, p, epoch, width):
    """Return supported contrasts, or None for insufficient coverage or rank."""
    t, depth, q = (np.asarray(a, dtype=float) for a in (t, depth, q))
    if not (
        p > 0
        and width > 0
        and t.ndim == 1
        and t.shape == depth.shape == q.shape
        and np.all(np.diff(t) > 0)
        and np.all(np.diff(q) >= 0)
        and np.isfinite(t + depth + q).all()
        and np.isfinite(p + epoch + width)
    ):
        raise ValueError("invalid clock or data")
    blocks = []
    for use in (q <= 11, q > 11):
        if use.sum() < 3000:
            return None
        time, flux, quarter = (a[use] for a in (t, depth, q))
        noise = _noise(time, flux, quarter)
        if noise is None:
            return None
        if not blocks:
            n = _choose(time, flux, quarter, p, epoch, width)
            if n is None:
                return None
        scene = Events(time, flux, quarter, p, epoch, width, n)
        if not blocks:
            if not np.any(~scene.anchor):
                return None
            shape = scene.shape()
        fit = scene.fit(shape, noise)
        if fit is None:
            return None
        blocks.append(fit)

    a, b = blocks
    z = (a["z"] + b["z"]) / np.sqrt(2.0)
    short = all(
        k["anchor"] >= 4
        and k["between"] >= 6
        and k["comparable"]
        and k["consistency"] >= 2 / 3
        for k in blocks
    )
    timing = (
        a["timing_bound"] / a["sigma"] + b["timing_bound"] / b["sigma"]
    ) / np.sqrt(2.0)
    extra = short and z >= 3.5 and z > timing and min(a["z"], b["z"]) >= 1.25
    # Quantize recorded diagnostics only after all comparisons.
    for block in blocks:
        for key, value in block.items():
            if isinstance(value, float):
                block[key] = float(f"{value:.7g}")
    return {
        "n": int(n),
        "extra": bool(extra),
        "short": bool(short),
        "score": float(f"{z:.7g}"),
        "timing_limit": float(f"{timing:.7g}"),
        "shape": list(shape),
        "early": a,
        "late": b,
    }
