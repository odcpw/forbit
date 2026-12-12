"""Offline volunteer computation. Only accepts numeric, bounded Gaia visit tables."""

import hashlib
import json
import os
import sys
from pathlib import Path

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from scipy.optimize import least_squares


def digest(obj):
    data = json.dumps(obj, allow_nan=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(data.encode()).hexdigest()


def solve(job):
    if (
        set(job) != {"visits", "source", "period", "algorithm"}
        or job["algorithm"] != "gaia-al-v1"
    ):
        raise ValueError("Unknown task")
    sid = job["source"]
    if not isinstance(sid, str) or not sid.isdecimal() or len(sid) > 19:
        raise ValueError("Expected a Gaia identifier")
    v = np.asarray(job["visits"], dtype=float)
    if (
        v.ndim != 2
        or v.shape[1] != 5
        or not 24 <= len(v) <= 600
        or not np.isfinite(v).all()
    ):
        raise ValueError("Expected 24–600 finite visits")
    t, s, pf, y, err = v.T
    span = np.ptp(t)
    period = float(job["period"])
    if (
        not 100 < span < 5000
        or not 10 <= period <= 6000
        or np.any(err < 0.02)
        or np.max(abs(v)) > 1e5
        or np.max(abs(pf)) > 2
    ):
        raise ValueError("Visits outside survey limits")
    s = np.deg2rad(s)
    proj = np.column_stack((np.sin(s), np.cos(s))) / err[:, None]
    base = np.column_stack((proj, proj * (t[:, None] / 365.25), pf / err))
    target = y / err
    if np.linalg.matrix_rank(base) < 5:
        raise ValueError("Degenerate astrometry")
    # Project out the five nuisance columns once, then fit batches of circular orbits.
    q = np.linalg.qr(base, mode="reduced")[0]
    residual = target - q @ (q.T @ target)
    grid = np.linspace(1 / 6000, 1 / 10, 12000)
    power = np.empty_like(grid)
    for a in range(0, len(grid), 256):
        f = grid[a : a + 256]
        angle = (2 * np.pi * f[:, None] * t)[..., None]
        x = np.concatenate((np.cos(angle) * proj, np.sin(angle) * proj), axis=2)
        x -= q @ (q.T @ x)
        r = x.swapaxes(1, 2)
        b = r @ residual
        coeff = np.linalg.pinv(r @ x, rcond=1e-10, hermitian=True) @ b[..., None]
        power[a : a + len(f)] = (b * coeff[..., 0]).sum(axis=1)
    if not np.isfinite(power).all():
        raise ValueError("Invalid frequency scan")
    seeds = [1 / period]
    peaks = np.flatnonzero(
        (power >= np.r_[-np.inf, power[:-1]]) & (power >= np.r_[power[1:], -np.inf])
    )
    for i in peaks[np.argsort(-power[peaks])]:
        if all(abs(grid[i] - f) * span > 0.36 for f in seeds):
            seeds.append(grid[i])
        if len(seeds) == 13:
            break

    def fit(par, full=False):
        freq, eccentricity, phase = par
        mean = 2 * np.pi * t * freq / span + phase
        anomaly = mean.copy()
        for _ in range(12):
            anomaly -= (anomaly - eccentricity * np.sin(anomaly) - mean) / (
                1 - eccentricity * np.cos(anomaly)
            )
        h = np.column_stack(
            (
                base,
                proj * (np.cos(anomaly) - eccentricity)[:, None],
                proj * (np.sqrt(1 - eccentricity**2) * np.sin(anomaly))[:, None],
            )
        )
        c, _, rank, _ = np.linalg.lstsq(h, target, rcond=None)
        if full:
            return c, rank
        return h @ c - target

    fits = []
    for i, f in enumerate(seeds):
        lo, hi = max(span / 6000, f * span - 0.38), min(span / 10, f * span + 0.38)
        for phi in np.arange(0.0, 6.0, 1.2 if i < 5 else 3.0):
            z = least_squares(
                fit,
                [np.clip(f * span, lo, hi), 0.38, phi],
                bounds=([lo, 0, -20], [hi, 0.90, 20]),
                max_nfev=80,
                ftol=1e-8,
            )
            if z.success:
                fits.append(z)
    distinct = []
    for z in sorted(fits, key=lambda x: x.cost):
        if (
            all(abs(z.x[0] - u.x[0]) > 0.35 for u in distinct)
            and fit(z.x, True)[1] == 9
        ):
            distinct.append(z)
    if len(distinct) < 2:
        raise ValueError("Fewer than two resolved fits")
    best, rival = distinct[:2]
    gap = rival.fun**2 - best.fun**2
    # Influence of individual visits with both orbit models frozen.
    models = []
    for z in distinct[:5]:
        c, _ = fit(z.x, True)
        models.append(
            dict(
                days=round(float(span / z.x[0]), 5),
                e=round(float(z.x[1]), 5),
                chi2=round(float(2 * z.cost), 3),
                parallax_mas=round(float(c[4]), 5),
                axis_mas=round(
                    float(np.linalg.svd(c[5:].reshape(2, 2), compute_uv=False)[0]), 5
                ),
            )
        )
    return dict(
        task=digest(job),
        visits=len(t),
        span_days=round(float(span), 2),
        grid=len(grid),
        models=models,
        delta_chi2=round(float(gap.sum()), 3),
        worst_deleted_delta=round(float(gap.sum() - gap.max()), 3),
        catalog_offset_cycles=round(float(abs(best.x[0] - span / period)), 4),
    )


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Run python orbit_worker.py task.json")
    path = Path(sys.argv[1])
    if path.stat().st_size > 128 * 1024:
        sys.exit("Oversize task")
    print(
        json.dumps(
            solve(json.loads(path.read_bytes())), allow_nan=False, sort_keys=True
        )
    )
