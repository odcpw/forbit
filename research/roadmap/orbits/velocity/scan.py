"""Find spectroscopic clocks with no photometric frequencies supplied."""

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal import lombscargle

LINES = "2805390d898327c2d44a78f6225fbccd42193727cef567efadd5d8e9e9c44bb7"


def design(t, f):
    angle = 2 * np.pi * f * t
    return np.column_stack([np.ones_like(t), np.cos(angle), np.sin(angle)])


def fit(t, y, w, f):
    x = design(t, f)
    s = np.sqrt(w)
    b, _, r, _ = np.linalg.lstsq(x * s[:, None], s * y, rcond=None)
    if r != 3:
        raise ValueError("singular design")
    return b


def scan(t, sq, w):
    low, high = 0.05, 10.0
    num = math.ceil((high - low) * 16 * np.ptp(t))
    grid = np.linspace(low, high, num + 1)
    step = grid[1] - grid[0]
    powers = np.concatenate(
        [
            lombscargle(
                t, sq, 4 * np.pi * grid[i : i + 4096], weights=w, floating_mean=True
            )
            for i in range(0, len(grid), 4096)
        ]
    )
    if not np.isfinite(powers).all():
        raise ValueError("invalid scan")

    def objective(f):
        b = fit(t, sq, w, 2 * f)
        return np.dot(w, (sq - design(t, 2 * f) @ b) ** 2)

    def best(lo, hi):
        support = (grid >= lo) & (grid <= hi)
        top = grid[support][np.argmax(powers[support])]
        top = min((lo, top, hi), key=objective)
        a, b = max(lo, top - step), min(hi, top + step)
        z = minimize_scalar(
            objective, bounds=(a, b), method="bounded", options={"xatol": 1e-11}
        )
        return min((a, top, z.x, b), key=objective)

    return best(low, high), best(0.1, 5.0)


def median(y, w):
    order = np.argsort(y)
    # At a half-weight plateau use the midpoint of the minimizer interval.
    c = np.cumsum(w[order])
    c[np.isclose(c, c[-1] / 2, atol=1e-12, rtol=0)] = c[-1] / 2
    return np.mean(
        [y[order[np.searchsorted(c, c[-1] / 2, side)]] for side in ("left", "right")]
    )


def single(rows):
    t, v1, v2 = np.asarray(rows).T
    d = np.abs(v1 - v2)
    m = (v1 + v2) / 2
    g = np.cumsum(np.r_[0, np.diff(t) > 0.75])
    w = 1 / np.bincount(g)[g]
    if np.any(np.diff(t) < 0) or max(g) < 8:
        raise ValueError("invalid visit groups")
    f, narrow = scan(t, d**2, w)
    losses = np.zeros((len(t), 6))
    folds = []
    for j in range(3):
        hold = g % 3 == j
        train = ~hold
        x, w0 = t[train], w[train]
        z = t[hold]
        freq, limited = scan(x, d[train] ** 2, w0)
        folds.append([f / freq, freq / limited])
        for i, h in enumerate((freq, 2 * freq, freq / 2)):
            b = fit(x, d[train] ** 2, w0, 2 * h)
            losses[hold, i] = np.abs(
                d[hold] - np.sqrt(np.maximum(0, design(z, 2 * h) @ b))
            )
        losses[hold, 3] = np.abs(d[hold] - median(d[train], w0))
        amp = fit(x, m[train], w0, freq)
        losses[hold, 4] = np.abs(m[hold] - design(z, freq) @ amp)
        losses[hold, 5] = np.abs(m[hold] - median(m[train], w0))
    return {
        "period": 1 / f,
        "groups": int(g[-1] + 1),
        "n": len(t),
        "limited": float(f / narrow),
        "refits": folds,
        "mae": list(np.average(losses, axis=0, weights=w)),
    }


def main(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != LINES:
        raise ValueError("wrong packet")
    data = json.loads(raw)
    rows = data.pop("visits")
    data["forecasts"] = [single(r) for r in rows]
    # Stabilize cross-machine binary libraries, retaining margins beyond scoring precision.
    for r in data["forecasts"]:
        r["period"] = round(r["period"], 6)
        r["limited"] = round(r["limited"], 6)
        r["refits"] = [[round(x, 6) for x in p] for p in r["refits"]]
        r["mae"] = [round(x, 3) for x in r["mae"]]
    print(json.dumps(data, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
