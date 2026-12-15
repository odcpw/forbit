"""A bounded trade between possible leakage and nominal exposure precision."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "round-three/blind"))
import estimator as base
import recurrence as ref

D = base.D
MAX_PRIMARY = 0.035
BUDGET = 100e-6
ARMS = ("nominal", "guarded", "rescue", "adaptive")


def fit(x, h, keep):
    """Return weights on a common sample grid, with round 03 support rules."""
    if keep.sum() < 4 or not any(h[keep] > 0.1):
        return None
    shoulder = keep & (h == 0)
    if not (any(shoulder & (x < 0)) and any(shoulder & (x > 0))):
        return None
    u, v = x[keep], h[keep]
    d = u - u.mean()
    spread = d @ d
    if len(d) * spread <= 1e-8:
        return None
    residual = v - v.mean() - d * ((d @ v) / spread)
    norm = residual @ residual
    if norm <= 0.1:
        return None
    weights = np.zeros_like(x)
    weights[keep] = residual / norm
    return weights


def leakage(weights, exposed):
    """Largest absolute primary contribution over independent bounded deficits."""
    w = weights[exposed]
    return MAX_PRIMARY * max(w[w > 0].sum(), -w[w < 0].sum())


def blend(clean, nominal, exposed, sigma):
    """Minimize a bound on white-noise MSE along a segment of valid fits."""
    if nominal is None:
        return clean
    bound = leakage(nominal, exposed)
    if clean is None:
        return nominal if bound <= BUDGET else None
    diff = nominal - clean
    den = sigma**2 * (diff @ diff) + bound**2
    if den == 0:
        return clean
    fraction = -(sigma**2) * (clean @ diff) / den
    ceiling = min(1, BUDGET / bound) if bound else 1
    return clean + min(ceiling, max(0, fraction)) * diff


def readout(t, y, first, second, raw, scatter, sigma):
    """Refit only separated cycles already supported on the unmasked data."""
    p, h, w = first
    q, e, v = second
    half = min(0.45 * q, 2 * v)
    outer = min(0.45 * q, half + D)
    rows = {arm: {} for arm in ARMS}
    for cycle in raw.cycle:
        center = e + q * cycle
        if abs(base.phase(center, p, h)) <= (w + v) / 2 + D:
            continue
        lo, hi = np.searchsorted(t, [center - outer - D, center + outer + D])
        dt = t[lo:hi] - center
        distance = abs(base.phase(t[lo:hi], p, h))
        out = distance > (w + D) / 2
        safe = distance > (w + D) / 2 + D
        x = dt / v
        template = (
            np.minimum(dt + D / 2, v / 2) - np.maximum(dt - D / 2, -v / 2)
        ).clip(min=0) / D
        inner = abs(dt) <= half
        nominal = fit(x, template, inner & out)
        if np.array_equal(inner & out, inner & safe):
            guarded = nominal
        else:
            guarded = fit(x, template, inner & safe)
        rescue = guarded
        if rescue is None:
            rescue = fit(x, template, (abs(dt) <= outer) & safe)
        adaptive = blend(rescue, nominal, ~safe, sigma)
        for arm, weights in zip(
            ARMS, (nominal, guarded, rescue, adaptive), strict=True
        ):
            if weights is None:
                continue
            energy = weights @ weights
            limit = leakage(weights, ~safe)
            if arm == "adaptive":
                if limit > BUDGET + 1e-12:
                    raise ArithmeticError("primary leakage budget exceeded")
                if (
                    rescue is not None
                    and energy * sigma**2 + limit**2
                    > (rescue @ rescue) * sigma**2 + 1e-15
                ):
                    raise ArithmeticError("risk increased relative to clean fit")
            rows[arm][int(cycle)] = (
                float(-weights @ y[lo:hi]),
                float(energy * scatter[arm] ** 2),
                float(limit),
            )
    return rows


def evaluate(t, y, first, second):
    """Replay the original decision and independently record alternative votes."""
    old = base.measure(t, y, first, second)
    p, h, w = first
    q, e, v = second
    dist = abs(base.phase(t, p, h))
    out = dist > (w + D) / 2
    safe = dist > (w + D) / 2 + D
    scatter = dict.fromkeys(ARMS, ref.noise(base.curve(t[safe], y[safe])))
    scatter["nominal"] = ref.noise(base.curve(t[out], y[out]))
    whole = base.curve(t, y)
    noise = ref.noise(whole)
    checks = {arm: [] for arm in ("separated", *ARMS)}
    for j in range(16):
        a = e + j * q / 16
        # Phase-specific, out-of-signal scatter sets weights. No fitted depth
        # or hidden primary timing shift participates in choosing support.
        off = safe & (abs(base.phase(t, q, a)) > (v + D) / 2 + D)
        if off.sum() < 3:
            raise ValueError("insufficient off-event points")
        sigma = ref.noise(base.curve(t[off], y[off]))
        raw = ref.events(whole, q, a, v, noise)
        rows = readout(t, y, first, (q, a, v), raw, scatter, sigma)
        use = abs(base.phase(a + q * raw.cycle, p, h)) > (w + v) / 2 + D
        mid = ((t[0] + t[-1]) / 2 - a) / q
        separated = ref.Events(raw.cycle[use], raw.depth[use], raw.variance[use])
        checks["separated"].append(ref.evidence(separated, mid))
        if j == 0:
            target = rows
        for key in ARMS:
            vals = list(rows[key].values())
            ev = ref.Events(
                np.array(list(rows[key]), dtype=int),
                np.array([z[0] for z in vals]),
                np.array([z[1] for z in vals]),
            )
            checks[key].append(ref.evidence(ev, mid))
    votes = {}
    for key, readings in checks.items():
        rank = base.rank(readings)
        votes[key] = bool(
            old["anchor"] and base.supported(readings[0]) and rank and rank <= 2
        )
        if key in ("guarded", "nominal"):
            score = readings[0].get("score")
            ref_score = old[key]["score"]
            if (
                (old["baseline"] and votes[key]) != old[key]["passed"]
                or len(target[key]) != old[key]["events"]
                or rank != old[key]["rank"]
            ):
                raise ArithmeticError("reference readout drift")
            if score != ref_score and not np.isclose(score, ref_score):
                raise ArithmeticError("reference score drift")
    return old, votes, target
