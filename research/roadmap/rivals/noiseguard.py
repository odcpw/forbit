"""Could a continuous oscillation explain the short train or the additional loss?"""

import sys
from pathlib import Path

import numpy as np
from scipy.fft import next_fast_len, rfft
from scipy.optimize import minimize_scalar

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint17"))
import model


def _center(y):
    residual = y - np.median(y)
    bound = 6 * model._mad(residual)
    return np.clip(residual, -bound, bound)


def _basis(t, frequencies):
    phase = (2 * np.pi * t[:, None]) * frequencies
    return np.column_stack((np.cos(phase), np.sin(phase)))


def _frequencies(t, y):
    """Use masked early rows only. FFT nominates, actual timestamps decide."""
    if len(t) < 500:
        return []
    y = _center(y)
    total = y @ y
    if total <= 0:
        return []
    step = model.CADENCE / 2
    cells = np.rint((t - t[0]) / step).astype(int)
    size = next_fast_len(4 * (cells[-1] + 1), real=True)
    df = 1 / (size * step)
    low, high = int(np.ceil(0.1 / df)), int(np.ceil(12 / df))
    tones = []
    residual = y
    for _ in range(3):
        gridded = np.bincount(cells, weights=residual)
        power = abs(rfft(gridded, n=size)[low:high]) ** 2
        i = int(np.argmax(power))
        if 2 * power[i] / len(t) < 0.025 * total:
            break

        def loss(f, residual=residual):
            phase = t * (2 * np.pi * f)
            return -((np.cos(phase) @ residual) ** 2 + (np.sin(phase) @ residual) ** 2)

        candidate = minimize_scalar(
            loss,
            method="bounded",
            bounds=(max(0.1, (low + i - 2) * df), min(12.0, (low + i + 2) * df)),
            options={"xatol": df / 100},
        )
        if not candidate.success:
            break
        x = _basis(t, tones + [candidate.x])
        coef = np.linalg.lstsq(x, y, rcond=None)[0]
        new = y - x @ coef
        if residual @ residual - new @ new < 0.04 * total:
            break
        tones.append(candidate.x)
        residual = new
    # A nonsinusoidal oscillation may have a first harmonic. Avoid proposing
    # a second copy of an already selected frequency within a quarter's resolution.
    return tones + [
        2 * f for f in tones if f <= 6 and min(abs(2 * f - g) for g in tones) > 1 / 90
    ]


def _subtract(t, depth, q, side, frequencies):
    x = np.column_stack((np.ones_like(t), _basis(t, frequencies)))
    adjusted = depth.copy()
    for quarter in np.unique(q):
        local = q == quarter
        keep = local & side
        if keep.sum() < 100:
            continue
        beta, _, _, sigma = np.linalg.lstsq(x[keep], _center(depth[keep]), rcond=None)
        if sigma[-1] >= 0.1 * sigma[0]:
            adjusted[local] -= x[local] @ beta
    return adjusted


def _supported(blocks):
    """Frozen joint17 cuts, applied without choosing a new divisor or profile."""
    z = sum(x["z"] for x in blocks) / np.sqrt(2)
    limit = sum(x["timing_bound"] / x["sigma"] for x in blocks) / np.sqrt(2)
    return (
        z >= 3.5
        and z > limit
        and all(
            x["anchor"] >= 4
            and x["between"] >= 6
            and x["comparable"]
            and x["consistency"] >= 2 / 3
            and x["z"] >= 1.25
            for x in blocks
        )
    )


def assess(t, depth, q, trial, fit):
    """Hold only if the same component shrinks in both blocks and support fails."""
    out = {
        "hold": False,
        "tones": 0,
        "assessed": False,
        "short_collapse": False,
        "extra_collapse": False,
        "short_retained": [None, None],
        "extra_retained": [None, None],
    }
    p, h, d = trial["period"], trial["epoch"], trial["duration"] * 24 / 24
    n = fit["n"]
    step = p / n
    # Use exactly the event coordinates from the preceding model.
    j = np.rint((t - h) / step)
    side = abs((t - h - j * step) / d) >= 1.7
    early = q <= 11
    train = early & side
    try:
        frequencies = _frequencies(t[train], depth[train])
        out["tones"] = len(frequencies)
        if not frequencies:
            return out
        adjusted = _subtract(t, depth, q, side, frequencies)
        blocks = []
        for use in (early, ~early):
            a, b, c = t[use], adjusted[use], q[use]
            noise = model._noise(a, b, c)
            if noise is None:
                return out
            scene = model.Events(a, b, c, p, h, d, n)
            block = scene.fit(fit["shape"], noise)
            if block is None:
                return out
            blocks.append(block)
    except np.linalg.LinAlgError:
        return out

    for field, label in (("baseline", "short"), ("extra", "extra")):
        before = [fit[k][field] for k in ("early", "late")]
        ratios = [
            b[field] / v if v > 0 else None for b, v in zip(blocks, before, strict=True)
        ]
        out[label + "_retained"] = [
            float(f"{r:.5g}") if r is not None and np.isfinite(r) else None
            for r in ratios
        ]
        out[label + "_collapse"] = all(
            r is not None and np.isfinite(r) and r <= 0.5 for r in ratios
        )
    out["assessed"] = True
    out["hold"] = bool(
        (out["short_collapse"] or out["extra_collapse"]) and not _supported(blocks)
    )
    return out
