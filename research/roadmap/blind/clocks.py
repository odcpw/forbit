"""Blind all-phase eclipse forecast and two confidence rankings. Positive = dimmer."""

from dataclasses import dataclass

import numpy as np
from astropy.timeseries import BoxLeastSquares

from ambiguity import distance

BIN = 10 / 1440
DURATIONS = [0.025, 0.05, 0.09, 0.15]
RATIOS = (1.0, 2.0, 0.5, 3.0, 1 / 3, 4.0, 0.25, 5.0, 0.2, 6.0, 7.0, 8.0)
PHASES = np.arange(7, 14) / 20


def box(t, p, h, w, exposure=BIN):
    """Integrated rectangular exposure. Zero outside eclipse, including intervening cycles."""
    d = abs((t - h + p / 2) % p - p / 2)
    return np.clip((w + exposure) / 2 - d, 0.0, exposure) / exposure


class Basis:
    """Project away a separate affine trend per observed day, also for each template."""

    def __init__(self, t, day):
        _, self.group = np.unique(day, return_inverse=True)
        self.mass = np.bincount(self.group)
        self.x = t - self.mean(t)
        self.xx = self.mean(self.x * self.x)
        self.xx[self.xx == 0] = 1

    def mean(self, v):
        return (np.bincount(self.group, v) / self.mass)[self.group]

    def residual(self, v):
        z = v - self.mean(v)
        return z - self.x * self.mean(z * self.x) / self.xx


@dataclass
class Model:
    period: float
    epoch: float
    width: float
    phase: float
    first: float
    second: float
    gain: float

    def predict(self, t):
        x = box(t, self.period, self.epoch, self.width)
        z = self.first * x
        if self.second > 0:
            z += self.second * box(
                t, self.period, self.epoch + self.phase * self.period, self.width
            )
        return z


def propose(t, y):
    """Fit early boxes, then locally refit their harmonics at a finer resolution."""
    bls = BoxLeastSquares(t, -y)
    # Log grid worst accumulated phase slip around 0.006 days over 30 days.
    grid = np.geomspace(0.2, 10.0, 10001)
    result = bls.power(grid, DURATIONS, oversample=5)
    peaks = []
    trials = []
    for ix in np.argsort(-result.power, kind="stable"):
        p0 = grid[ix]
        if any(abs(p0 / q - 1) < 0.015 for q in peaks):
            continue
        peaks.append(p0)
        for scale in RATIOS:
            p = p0 * scale
            if 0.397 <= p <= 10.06 and all(abs(p / q - 1) > 0.006 for q in trials):
                trials.append(p)
        if len(peaks) == 4:
            break
    for p in trials:
        local = np.clip(p * (1 + np.arange(-20, 21) * 0.00025), 0.4, 10.0)
        fit = bls.power(local, [w for w in DURATIONS if w <= 0.19 * p], oversample=10)
        j = np.argmax(fit.power)
        yield float(local[j]), float(fit.transit_time[j]), float(fit.duration[j])


def fit(t, y, basis, sigma, p, h, w):
    """Profile the positive primary, then a positive secondary at each allowed phase."""
    x = basis.residual(box(t, p, h, w))
    xx, xy = x @ x, x @ y
    if xx < 1.0e-6 or xy <= 0:
        return None
    a = xy / xx
    best = Model(p, h, w, 0.5, a, 0.0, a * xy)
    # Additional depth and seven searched phases, in residual sum of squares.
    penalty = sigma**2 * (np.log(len(t)) + 2 * np.log(len(PHASES)))
    for phase in PHASES:
        z = basis.residual(box(t, p, h + p * phase, w))
        zx = z @ x / xx
        r = z - zx * x
        rr = r @ r
        if rr < 1.0e-6:
            continue
        b = (y @ r) / rr
        if b <= 0 or a - zx * b <= 0:
            continue
        gain = a * xy + b * b * rr - penalty
        if gain > best.gain:
            best = Model(p, h, w, phase, a - zx * b, b, gain)
    return best


def measure(t, flux):
    """No identity, catalogue information, group or injected period reaches this function."""
    stamp = np.floor((t - t[0]) / BIN).astype(int)
    n = np.bincount(stamp)
    good = n >= 4
    t, y = (np.bincount(stamp, v)[good] / n[good] for v in (t, flux))
    if len(t) < 1440 or np.ptp(t) < 18:
        return None
    t = t - t[0]
    day = np.floor(t).astype(int)
    # One held day in each three-day run, cycling its position to break regular aliases.
    held = day % 3 == (day // 3) % 3
    train = ~held
    if train.sum() < 900 or held.sum() < 450:
        return None
    a, b = t[train], t[held]
    A, B = Basis(a, day[train]), Basis(b, day[held])
    baseline = np.median(y[train])
    if not (baseline > 0):
        return None
    loss = 1 - y / baseline
    u, v = A.residual(loss[train]), B.residual(loss[held])
    diff = np.diff(u)[np.diff(a) < 1.5 * BIN]
    if len(diff) < 300:
        return None
    sigma = max(1.0e-7, 1.4826 * np.median(abs(diff - np.median(diff))) / np.sqrt(2))
    fits = [fit(a, u, A, sigma, *guess) for guess in propose(a, u)]
    models = sorted([m for m in fits if m], key=lambda m: -m.gain)
    if not models:
        return None
    win = models[0]
    rivals = [m for m in models if abs(m.period / win.period - 1) >= 0.01]
    if not rivals:
        return None

    # Every rival predicts the very same samples. Profiling the local continuum
    # also penalizes a predicted eclipse where the observations stayed flat.
    def improvement(profile):
        z = B.residual(profile)
        return (2 * (v @ z) - z @ z) / sigma**2

    primary = win.predict(b)
    others = [r.predict(b) for r in rivals]
    other_gains = [improvement(r) for r in others]
    gain = improvement(primary)
    margin = gain - max(0.0, max(other_gains))
    # Geometric bound on separating this fixed forecast from a rescaled rival.
    # Include a flat rival and allow one entire damaged day per explanation.
    gap = min(
        distance(b, primary, r, sigma, day[held], bad=1)
        for r in others + [np.zeros_like(b)]
    )
    clean = min(
        distance(b, primary, r, sigma, day[held], bad=0)
        for r in others + [np.zeros_like(b)]
    )
    # Under a null secondary, refit the primary depth on training days alone.
    x = A.residual(box(a, win.period, win.epoch, win.width))
    single = max(0.0, (x @ u) / (x @ x)) * box(b, win.period, win.epoch, win.width)
    extra = gain - improvement(single) if win.second > 0 else 0.0
    return dict(
        period=float(win.period),
        margin=float(margin),
        gap=float(gap),
        clean=float(clean),
        gain=float(gain),
        secondary=float(extra),
        candidates=len(models),
        guard=float(min(margin, gap**2)),
        held=len(b),
        noise=float(sigma),
        bank=[m.period for m in models],
    )
