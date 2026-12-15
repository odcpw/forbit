"""Controlled development example. No archive inputs or detector changes."""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "round-four" / "physical"))
from attribution import amplitude, anchored, template
from bridge import leverage
from experiment import DEPTH, image


def after_drift(visits, period, epoch, primary_floor):
    """Conservative extra requirement for a large fixed circular RV amplitude."""
    t, y, error = np.asarray(visits, dtype=float).T
    if (
        not np.isfinite([t, y, error]).all()
        or np.any(error <= 0)
        or len(np.unique(np.floor(t))) != len(t)
    ):
        return False
    if not leverage(t, (period, epoch, 0, 0)):
        return False
    x = template(t, period, epoch, 0, 0)
    threshold = amplitude(primary_floor, 0.08, period, 0)
    for j in range(-1, len(t)):
        use = np.arange(len(t)) != j
        dates = t[use]
        sigma = error[use]
        design = (
            np.column_stack((np.ones(len(dates)), dates - dates.mean()))
            / sigma[:, None]
        )
        q = np.linalg.qr(design)[0]

        def residual(values, q=q, use=use, sigma=sigma):
            z = values[use] / sigma
            return z - q @ (q.T @ z)

        a, b = residual(x), residual(y)
        info = a @ a
        if not info > 0:
            return False
        k = (a @ b) / info
        if not k - 5 / np.sqrt(info) > threshold or np.linalg.norm(
            b - k * a
        ) ** 2 > 4 * (len(dates) - 3):
            return False
    return True


def demo():
    # The same high S/N image of a dip at the target is compatible with different RV clocks.
    rolls = []
    anchors = [
        (np.array([i, 0]), np.zeros(2), 2016.0, 0.015, 0.004, 0.01) for i in (0, 1)
    ]
    plates = {}
    primary = image(0, 0, 0.8)
    for i in (0, 1):
        rolls.append((i, DEPTH * primary, DEPTH / 100, primary, image(1 - i, i, 0.8)))
        plates[i] = (np.zeros(2), i * np.pi / 2, 2016.0, 0.03, 0.01)
    period = 120.0
    orbit = (period, 0.0, 0.0, 0.0)
    schedules = {
        "two_quadratures": np.r_[np.arange(28, 34), np.arange(208, 214)],
        "distributed": np.arange(12) * 17.0 + 28,
    }
    results = {}
    for schedule, t in schedules.items():
        coverage = leverage(t, (period, 0, 0, 0))
        for scenario, y in {
            "drift": (t - 120.5) * 17.5 / 90,
            "circular": -17.5 * np.sin(2 * np.pi * t / period),
        }.items():
            visits = np.column_stack([t, y, np.ones(len(t))])
            old = anchored(
                rolls, anchors, plates, visits=visits, orbit=orbit, min_primary=0.4
            )
            passed = old["action"] == "inspect mass" and after_drift(
                visits, period, 0, 0.4
            )
            results[f"{schedule} {scenario}"] = {
                "previous": old["action"],
                "phase_support": coverage,
                "keeps_mass_review": passed,
            }
    return results


if __name__ == "__main__":
    print(json.dumps(demo(), sort_keys=True, indent=2))
