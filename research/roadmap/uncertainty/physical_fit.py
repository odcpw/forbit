"""Joint test of alternating depths, a second train and stellar oscillations."""

import sys
from pathlib import Path

import numpy as np

sys.path.extend(
    str(Path(__file__).resolve().parents[1] / name) for name in ("joint17", "rivals")
)
import model
import noiseguard


def _pulse(t, trial, shape, m):
    u = t - trial["epoch"]
    w = trial["duration"]
    step = trial["period"] / m
    x = (u - np.rint(u / step) * step) / w
    return model._profile(x, model.CADENCE / w, *shape)[0]


def _events(t, depth, q, trial, fit, m, tones):
    """Compress each event to a unit-noise contrast, applied to every term."""
    n = fit["n"]
    period, h, w = (trial[k] for k in ("period", "epoch", "duration"))
    scene = model.Events(t, depth, q, period, h, w * 24 / 24, n)
    pulse, delta = model._profile(scene.x, scene.exposure, *fit["shape"])
    a = scene.detrend(delta)
    aa = scene.total(a * a)
    b = scene.detrend(pulse)
    b -= a * (scene.total(a * b) / np.where(aa > 1e-12, aa, np.inf))[scene.idx]
    energy = scene.total(b * b)
    good = energy > 0.3
    if np.sum(good & scene.anchor) < 2 or np.sum(good & ~scene.anchor) < 3:
        return None
    scale = np.sqrt(energy[good])

    def contrast(values):
        return scene.total(b * values)[good] / scale

    day = scene.day[good]
    cycles = np.rint(day / (period / n)).astype(int)
    anchor = scene.anchor[good]
    target = contrast(model._profile(scene.x, scene.exposure, 1.0, 0.20)[0]) * anchor
    span = np.ptp(day)
    parts = min(int(span / 90), int(np.sum(~anchor) // 3))
    tau = parts * (day - day.min()) / span
    trend = np.maximum(0.0, 1.0 - abs(tau[:, None] - np.arange(parts + 1)))
    base = np.column_stack((target, trend * scale[:, None]))
    terms = []
    if n > 2:
        terms.append(scale * (1.0 - 2.0 * (cycles % 2)))
    ts = h + scene.day[scene.idx] + scene.x * (w * 24 / 24)
    if m:
        terms.append(contrast(_pulse(ts, trial, fit["shape"], m)))
    if tones:
        terms.extend(contrast(v) for v in noiseguard._basis(ts, tones).T)
    sample = np.column_stack((base, *terms, contrast(scene.y)))
    return sample, base.shape[1], scene.quarter[good]


def _adjust(t, y, trial, fit, m, tones, events):
    """Stack disjoint side rows and eliminate the local oscillation amplitudes."""
    k = 2 * len(tones)
    fixed = events.shape[1] - k - 1
    keep = list(range(fixed)) + [-1]
    if not (tones or m) or len(t) < 100:
        return events[:, keep]
    local = y - np.median(y)
    sigma = max(model._mad(local), 1.0)
    columns = []
    weights = np.minimum(1.0, 6.0 * sigma / np.maximum(1.0, abs(local)))
    if m:
        pulse = _pulse(t, trial, fit["shape"], m)
        columns.append(pulse)
        weights[pulse > 0] = 1.0
    if tones:
        columns.extend(noiseguard._basis(t, tones).T)
    # Remove the side intercept. QR preserves every inner product including
    # those with the response, and does not mix different quarters.
    background = np.column_stack((*columns, local))
    center = weights @ background / weights.sum()
    rows = np.linalg.qr(np.sqrt(weights)[:, None] * (background - center), mode="r")
    data = np.zeros((len(rows), events.shape[1]))
    data[:, -rows.shape[1] :] = rows
    both = np.vstack((events, data))
    common = both[:, keep]
    if not k:
        return common
    u, s, _ = np.linalg.svd(both[:, fixed:-1], full_matrices=False)
    if s[0] <= 0 or s[-1] < 0.1 * s[0]:
        return common
    return common - u @ (u.T @ common)


def _influence(design):
    """Linear functional estimating the excess after profiling the other terms."""
    g = design[:, 0]
    x = design[:, 1:]
    r = g - x @ np.linalg.lstsq(x, g, rcond=1e-9)[0]
    power = r @ r
    if power <= 1e-5 * (g @ g):
        return None
    return r / power


def _block(t, y, q, side, trial, fit, m, tones):
    noise = model._noise(t, y, q)
    events = _events(t, y, q, trial, fit, m, tones)
    if noise is None or events is None:
        return None
    sample, base, quarters = events
    old = _influence(sample[:, :base])
    if old is None:
        return None
    rows, weights = [], []
    for quarter in np.unique(q):
        choose = (q == quarter) & side
        use = quarters == quarter
        part = _adjust(t[choose], y[choose], trial, fit, m, tones, sample[use])
        rows.append(part)
        weights.append(np.pad(old[use], (0, len(part) - use.sum())))
    idx = np.repeat(np.arange(len(rows)), list(map(len, rows)))
    joint = np.vstack(rows)
    x, response = joint[:, :-1], joint[:, -1]
    full = _influence(x)
    if full is None:
        return None
    # The joint influence and residual are orthogonal to local tones.
    # The gross influence still acts on the unprojected event measurements.
    delta = np.concatenate(weights) - full
    residual = response - x @ np.linalg.lstsq(x, response, rcond=1e-9)[0]

    def err(u):
        v = u @ u
        score = np.bincount(idx, weights=u * residual)
        lev = np.bincount(idx, weights=u * u) / max(v, 1e-20)
        return np.sqrt(
            max(noise**2 * v, np.sum(score * score / np.maximum(0.1, 1.0 - lev)), 1e-12)
        )

    return (
        old @ sample[:, -1],
        full @ response,
        err(full),
        err(delta),
        full @ full / (old @ old),
    )


def assess(t, depth, q, trial, fit, rivals):
    """Test one nominated combination. Never pick a new clock or late rival."""
    p, h, w = (trial[k] for k in ("period", "epoch", "duration"))
    step = p / fit["n"]
    side = abs(((t - h) - np.rint((t - h) / step) * step) / (w * 24 / 24)) >= 1.7
    early = q <= 11
    short = rivals["short"]
    m = short["divisor"] if short["early"] >= 3 else 0
    out = {"hold": False, "assessed": False, "rival": bool(m), "parity": fit["n"] > 2}
    try:
        train = side & early
        tones = (
            noiseguard._frequencies(t[train], depth[train])
            if rivals["background"]["tones"]
            else []
        )
        out["tones"] = len(tones)
        if not (tones or m or out["parity"]):
            return out
        blocks = []
        for use in (early, ~early):
            v = _block(t[use], depth[use], q[use], side[use], trial, fit, m, tones)
            if v is None or not np.isfinite(v).all():
                return out
            blocks.append(v)
    except np.linalg.LinAlgError:
        return out
    raw, adj, se, paired_se, ratio = np.array(blocks).T
    original = np.array([fit[k]["extra"] for k in ("early", "late")])
    if np.any(original <= 0):
        return out
    retained = np.divide(adj, raw, out=np.full_like(adj, np.nan), where=raw > 0)
    change = (raw - adj) / paired_se
    z = adj / se
    replicated = z.min() >= 1.25 and z.sum() / np.sqrt(2) >= 3.5
    hold = (
        np.all(raw > 0.5 * original)
        and np.all(retained <= 2 / 3)
        and np.mean(retained) <= 0.5
        and change.min() >= 2
        and change.sum() / np.sqrt(2) >= 4
        and not replicated
    )
    out.update(assessed=True, hold=bool(hold), residual_support=bool(replicated))
    for name, pair in (
        ("gross_ratio", raw / original),
        ("retained", retained),
        ("change_z", change),
        ("residual_z", z),
        ("variance_ratio", ratio),
    ):
        out[name] = [float(f"{x:.5g}") if np.isfinite(x) else None for x in pair]
    return out
