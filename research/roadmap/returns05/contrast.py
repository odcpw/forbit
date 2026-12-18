"""Choose a follow-up using only predicted light and observing times."""

import sys
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "blind"))
from clocks import BIN, Basis, Model, fit, propose

LIMIT = 3.29
OFFSETS = (-0.00025, -0.000125, 0.0, 0.000125, 0.00025)


def bins(t, y=None):
    stamp = np.floor((t - t[0]) / BIN).astype(int)
    n = np.bincount(stamp)
    ok = n >= 4

    def mean(a):
        return np.bincount(stamp, a)[ok] / n[ok]

    return mean(t), None if y is None else mean(y)


def early(t, flux, old):
    """Reconstruct the exact winner and its strongest held rival on retired data."""
    if old is None:
        return None
    time, y = bins(t, flux)
    x = time - time[0]
    day = np.floor(x).astype(int)
    held = day % 3 == (day // 3) % 3
    a, b = x[~held], x[held]
    A, B = Basis(a, day[~held]), Basis(b, day[held])
    loss = 1 - y / np.median(y[~held])
    u, v = A.residual(loss[~held]), B.residual(loss[held])
    sigma = old["noise"]
    models = [fit(a, u, A, sigma, *guess) for guess in propose(a, u)]
    models = sorted((m for m in models if m), key=lambda m: -m.gain)
    if [m.period for m in models] != old["bank"] or models[0].period != old["period"]:
        raise ValueError("original periods not reproduced")

    def evaluate(m):
        z = B.residual(m.predict(b))
        return (2 * (v @ z) - z @ z) / sigma**2

    win = models[0]
    other = max(
        (m for m in models if abs(m.period / win.period - 1) >= 0.01), key=evaluate
    )
    gain = evaluate(win)
    if gain != old["gain"] or gain - max(0.0, evaluate(other)) != old["margin"]:
        raise ValueError("original held predictions not reproduced")
    return {
        "pair": [asdict(win), asdict(other)],
        "sigma": sigma,
        "pivot": float((a[-1] + a[0]) / 2),
        "origin": float(time[0]),
    }


def support(pos, neg):
    """A feasible separating direction with a lower bound checked in sample space."""
    # Conv(pos) - Conv(neg) is the convex hull of pairwise differences.
    bank = (pos[:, None, :] - neg[None, :, :]).reshape(-1, pos.shape[1])
    gram = bank @ bank.T
    j = int(np.argmin(np.diag(gram)))
    w = np.zeros(len(bank))
    w[j] = 1
    for _ in range(256):
        g = gram @ w
        j = int(np.argmin(g))
        norm = w @ g
        gain = norm - g[j]
        if gain <= 1.0e-9 * max(1.0, norm):
            break
        step = min(1.0, gain / max(1.0e-30, norm - 2 * g[j] + gram[j, j]))
        w *= 1 - step
        w[j] += step
    d = w @ bank
    upper = float(np.linalg.norm(d))
    direction = d / upper if upper > 1.0e-12 else np.zeros_like(d)
    low, high = float(np.min(pos @ direction)), float(np.max(neg @ direction))
    return direction, {
        "gap": max(0.0, low - high),
        "upper": upper,
        "mid": (low + high) / 2,
    }


def design(t, forecast, robust):
    """t is relative to the first valid early cadence. No late flux argument."""
    times, _ = bins(t)
    if forecast is None or len(times) < 1440 or np.ptp(times) < 18:
        return None
    day = np.floor(times - times[0]).astype(int)
    times = times - forecast["origin"]
    A = Basis(times, day)
    grids = []
    for model in forecast["pair"]:
        m = Model(**model)
        profiles = []
        for step in OFFSETS if robust else (0.0,):
            # Anchor the early phase and keep the duration in absolute time.
            p = replace(
                m,
                period=m.period * (1 + step),
                epoch=m.epoch + (m.epoch - forecast["pivot"]) * step,
            )
            profiles.append(A.residual(p.predict(times)) / forecast["sigma"])
        grids.append(np.array(profiles))
    d, info = support(grids[0], np.vstack([*grids[1], np.zeros_like(times)]))
    return info, d, A


def decide(t, flux, forecast, robust, info):
    fit = design(t, forecast, robust)
    if info is None:
        if fit is not None:
            raise ValueError("unexpected fit")
        return None
    if fit is None or fit[0] != info:
        raise ValueError("forecast changed")
    _, d, A = fit
    _, f = bins(t, flux)
    y = A.residual(1 - f / np.median(f)) / forecast["sigma"]
    return float(y @ d - info["mid"])
