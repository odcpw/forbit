"""Synthetic joint observations and deliberate conflicts. No promotion path."""

import json
import sys
from collections import Counter
from dataclasses import replace
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from joint import (
    BODIES,
    CLASSES,
    RATIOS,
    Roll,
    Scene,
    Star,
    geometry,
    posterior,
    response,
    rotation,
)


def simulate(seed, family, schedule=None, offset=False):
    rng = np.random.default_rng(seed)
    if schedule is None:
        p = rng.uniform(3.0, 7.0)
        t = 2458500.0
        visits = [np.sort(t + rng.uniform(0, 300, n)) for n in (30, 14)]
        rolls = (0.0, rng.uniform(0.6, 2.4))
        cycles = np.array([31, 42, 59])
    else:
        p, t, visits, rolls, cycles = schedule
    near = rng.choice([0.18, 0.45, 1.4])
    stars = (
        Star(1.0, 1.0, 0.82, (0.0, 0.0), (0.01, 0.005), 0.025, 0.005),
        Star(0.83, 0.82, 0.18, (near, -0.1), (-0.01, 0.01), 0.025, 0.005),
    )
    source = int(family.startswith("neighbor"))
    star = stars[source]
    body = BODIES[family.split("_")[1]][rng.integers(3)]
    b = rng.choice([0.0, 0.25, 0.5, 0.7])
    if offset:
        body = (body[0] * 1.035, body[1] * 1.025)
        b += 0.025
    depth, total, flat, semi = geometry(star, body, b, p)
    dt, dp = 0.0003, 0.0000003
    ratio = RATIOS[seed % 3] if schedule is None else 1.0
    clock = ((p + rng.normal() * dp) / ratio, t + rng.normal() * dt, dp / ratio, dt)
    true_position = np.array(star.xy) + rng.normal(size=2) * star.sigma_position
    true_motion = np.array(star.motion) + rng.normal(size=2) * star.sigma_motion
    plates = []
    for i, theta in enumerate(rolls):
        years = 3.0 + i * 2.0
        # Reproject the exact displaced PSF. The fitter linearizes these errors.
        x, y = (
            rotation(theta) @ (true_position + years * true_motion)
            + rng.normal(size=2) * 0.02
        )
        width = 0.75 + 0.08 * i
        expected = (
            depth
            * (1 + rng.normal() * 0.025)
            * response(9, x, y, width * (1.02 if offset else 1))
        )
        sigma = np.full(expected.shape, rng.choice([0.00012, 0.00045]))
        plates.append(
            Roll(
                expected + rng.normal(size=sigma.shape) * sigma,
                sigma,
                years,
                theta,
                width,
                0.02,
                0.025,
            )
        )
    precision = 0.004
    durations = (
        total + rng.normal() * precision,
        flat + rng.normal() * precision,
        precision,
        precision,
    )
    velocities = []
    for times in visits:
        sigma = rng.uniform(0.04, 0.08, len(times))
        drift = (times - times.mean()) * 0.003 + rng.uniform(-5.0, 5.0)
        v = drift + rng.normal(size=len(times)) * sigma
        if not source:
            v -= semi * np.sin(2 * np.pi * (times - t) / p)
        velocities.append(np.column_stack([times, v, sigma]))
    ground = tuple((t + k * p + rng.normal() * 0.001, 0.001) for k in cycles)
    return Scene(
        clock, stars, tuple(plates), durations, tuple(velocities), ground
    ), ratio


def demo():
    # Equal numbers for each source, body and clock family in each group.
    diagnostics = {}
    for offset in (False, True):
        tally = Counter()
        for j in range(96):
            family = CLASSES[j % 4]
            scene, ratio = simulate(2026121500 + j + 96 * offset, family, offset=offset)
            result = posterior(scene)
            right = result["family"] == family and result["period_factor"] == ratio
            changed = posterior(scene, priors=(0.7, 0.1, 0.1, 0.1))
            tally["family_changes_under_shifted_prior"] += int(
                changed["family"] != result["family"]
            )
            tally["scenes"] += 1
            tally["leading_model_and_period_correct"] += int(right)
            tally["held"] += int(bool(result["holds"]))
            tally["unheld_correct"] += int(right and not result["holds"])
            tally["unheld_incorrect"] += int(not right and not result["holds"])
        diagnostics["perturbed" if offset else "on_grid"] = dict(tally)
    original, _ = simulate(303, "target_planet")
    conflicting, _ = simulate(303, "target_binary")
    unresolved = replace(
        original.stars[1], xy=original.stars[0].xy, motion=original.stars[0].motion
    )
    controls = {
        "unresolved": replace(original, stars=(original.stars[0], unresolved)),
        "no_velocity": replace(original, velocities=()),
        "one_roll": replace(original, rolls=original.rolls[:1]),
        "ground_absent": replace(original, ground=()),
        "no_duration": replace(original, durations=()),
        "contradictory_velocity": replace(original, velocities=conflicting.velocities),
        "bad_ground_clock": replace(
            original, ground=tuple((t + 0.2, s) for t, s in original.ground)
        ),
    }
    flags = {key: posterior(scene)["holds"] for key, scene in controls.items()}
    if not all(flags.values()):
        raise ValueError("unsafe diagnostic")
    return {
        "development": diagnostics,
        "holds": flags,
        "fresh_validation": False,
        "production_eligible": False,
    }


if __name__ == "__main__":
    print(json.dumps(demo(), indent=2, sort_keys=True))
