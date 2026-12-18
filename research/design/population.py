"""Four synthetic potential visits per host. Keep the simulator outside both detectors."""

import math
import sys
from functools import partial
from pathlib import Path

import numpy as np
from scipy.signal import lfilter

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "selective"))
import trial

base = trial.base
DOMAIN = "single-visit-design-v3"
DT = 1.0 / 48


def manifest(seed, i):
    """Synthetic archive metadata. No source, flux, measured scatter or actual gaps."""
    r = base.rng(seed, i, DOMAIN + "/calendar")
    years = np.sort(r.choice(7, size=4, replace=False))
    starts = 3250 + 365.25 * years + r.uniform(0, 32, 4)
    # Condition only on availability of an affordable alternative. Draw prices
    # before observing the light curve, even for the baseline visit.
    while True:
        spans = r.uniform(20, 28, 4)
        costs = np.rint(65536 + (spans / DT) * r.uniform(2600, 3900, 4))
        if costs[1:].min() < costs[0]:
            break
    return [
        dict(sector=j, start=float(t), end=float(t + days), bytes=int(cost))
        for j, (t, days, cost) in enumerate(zip(starts, spans, costs, strict=True), 1)
    ]


def _source(seed, i):
    token = base.key(seed, i, DOMAIN + "/source")
    name, bank, label, a, child = trial.draw(token, i)
    # Fixed for all potential visits of the same host. No class-specific
    # sampling of times, noise levels, prices or centroid availability.
    r = base.rng(child, i, "later-source")
    a.update(
        blend_scale=r.uniform(0.10, 3.25),
        motion=r.uniform(0.08, 1.10),
        colour=r.uniform(0.45, 1.40),
        contaminant_depth=r.uniform(0.40, 2.00),
    )
    return name, bank, label, a, child


def _window(child, i, label, a, item):
    """Hidden sampling, error bars and ideal primary dip, with no measured flux."""
    r = base.rng(child, i, f"sampling/{item['sector']}")
    span = item["end"] - item["start"]
    elapsed = (np.arange(math.floor(span / DT)) + 0.5) * DT
    keep = abs(elapsed - span * r.uniform(0.4, 0.6)) > r.uniform(0.15, 0.65)
    if r.random() < 0.15:
        keep &= abs(elapsed - r.uniform(0, span)) > r.uniform(1, 4)
    keep &= r.random(len(elapsed)) > r.uniform(0.04, 0.16)
    t = item["start"] + elapsed[keep]
    t += 0.003 * np.sin(2 * np.pi * t / 365.25)
    e = (
        a["sigma"]
        * a["t_scale"]
        * r.uniform(0.80, 1.35)
        * r.uniform(0.85, 1.20, len(t))
    )
    scale = r.uniform(0.80, 1.20)
    depth = scale * trial.signal("T", t, DT, label, a)
    return t, e, depth, scale, keep


def _reveal(child, i, label, a, items, sector):
    """One immutable potential outcome, independent of call order."""
    if type(sector) is not int or not 1 <= sector <= len(items):
        raise ValueError("Sector outside manifest")
    t, e, dip, aperture, keep = _window(child, i, label, a, items[sector - 1])
    r = base.rng(child, i, f"observations/{sector}")
    n = len(t)
    # A stationary Gaussian AR(1) on the complete grid, then subsampled.
    rho = math.exp(-DT / r.uniform(0.035, 0.30))
    z = r.normal(size=len(keep))
    z[1:] *= math.sqrt(1 - rho**2)
    red = lfilter([1.0], [1.0, -rho], z)[keep]
    y = e * (
        r.normal(size=n) * r.uniform(0.85, 1.25)
        + r.uniform(0.07, 0.45) * red
        + r.normal(0, 0.55)
    )
    y += (
        a["sigma"]
        * a["stellar_amp"]
        * r.uniform(0.6, 1.5)
        * np.sin(
            2 * np.pi * t / a["stellar_period"] + a["stellar_phase"] + r.normal(0, 0.55)
        )
    )
    for _ in range(r.poisson(1.8)):
        y += (
            np.median(e)
            * r.uniform(-4, 4)
            * np.exp(-0.5 * ((t - r.choice(t)) / r.uniform(0.01, 0.11)) ** 2)
        )
    dx, dy = r.normal(size=(2, n))
    if not a["centroid_available"] or r.random() < 0.25:
        dx = dy = None

    kind, p, w = label["kind"], label["period"], label["width"]
    epoch = a["epoch"] + a["shift"]
    if kind in ("target", "binary", "blend"):
        if kind == "blend":
            dip *= a["blend_scale"]
            if dx is not None:
                move = dip / e * a["motion"]
                dx += move * math.cos(a["direction"])
                dy += move * math.sin(a["direction"])
        y -= dip
        if kind == "binary":
            h = epoch + p * a["secondary_phase"]
            ratio = a["binary_ratio"] * a["dilution"] * a["colour"] * aperture
            y -= a["depth"] * ratio * base.eclipse(t, p, h, 0.85 * w, 0.38, DT)
    elif kind == "wave":
        phase = 2 * np.pi * (t - epoch) / p + r.normal(0, 0.25)
        y -= (
            a["depth"] * r.uniform(0.3, 0.9) * (np.cos(phase) + 0.2 * np.cos(2 * phase))
        )
    if a["contamination"]:
        q = a["other"]
        y -= (
            a["depth"]
            * a["contaminant_depth"]
            * aperture
            * base.eclipse(t, q, q * a["offset"], w, 0.3, DT)
        )
    return "T", t, y, e, np.full(n, sector, dtype=np.int32), dx, dy


def host(seed, i):
    """Controller API. Give the planner only K, the period bank and the manifest."""
    name, bank, label, a, child = _source(seed, i)
    first = trial.instrument(child, i, "K", label, a)
    items = manifest(seed, i)
    # Keep the simulator's copy separate from any mutation of the planner's list.
    reveal = partial(_reveal, child, i, label, a, items)
    return name, first, bank, [dict(x) for x in items], reveal


def truth(seed, i):
    """Scoring only. Fix the weak subgroup to the baseline observation for all arms."""
    name, _, label, a, child = _source(seed, i)
    _, e, dip, _, _ = _window(child, i, label, a, manifest(seed, i)[0])
    strength2 = float(np.sum((dip / e) ** 2))
    label.update(weak=strength2 < 9.0, missed=strength2 == 0.0)
    return name, label
