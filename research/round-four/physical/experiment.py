"""Paired, openly simulated counterfactuals, reusing the round-three primary depth."""

import json
import sys
from collections import Counter, defaultdict
from math import pi
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from attribution import amplitude, anchored, inspect, template

ORBIT = (4.0, 0.0, 0.5, pi / 2)
PRIMARY = 0.45
DEPTH = 7039.4735e-6
SEED = 936442


def image(x, y, width):
    j, i = np.mgrid[-4:5, -4:5]
    p = np.exp(-((i - x) ** 2 + (j - y) ** 2) / (2 * width**2))
    return p / p.sum()


def reference(rng, angle, separation, origins):
    # Simulate a distinct reference instrument and an external plate solution.
    # Only the true scene and camera geometry are shared with the image model.
    sky = [np.zeros(2), separation * np.array([np.cos(angle), np.sin(angle)])]
    anchors = []
    for xy in sky:
        motion = rng.normal(0, 0.06, 2)
        anchors.append(
            (
                xy + 4 * motion + rng.normal(0, 0.015, 2),
                motion + rng.normal(0, 0.004, 2),
                2016.0,
                0.015,
                0.004,
                0.01,
            )
        )
    plates = {
        i: (p + rng.normal(0, 0.025, 2), i * pi / 2, 2012.0, 0.03, 0.01)
        for i, p in enumerate(origins)
    }
    return anchors, plates


def scenes(rng, separation, snr, contrast, reference_rng):
    """Matched observation conditions for three counterfactual white-light events."""
    target, other, origins = [], [], []
    angle = rng.uniform(-pi, pi)
    for roll in range(2):
        a = angle + roll * pi / 2
        pos = rng.uniform(-0.3, 0.3, 2)
        origins.append(pos)
        offset = pos + separation * np.array([np.cos(a), np.sin(a)])
        near = image(*pos, 0.8)
        far = image(*offset, 0.8)
        noise = DEPTH * np.linalg.norm(near - near.mean()) / snr
        residual = noise * rng.normal(size=near.shape) + rng.normal(0, noise)
        # Small position and PSF mismatches are unknown to the fitting code.
        shift = rng.normal(0, 0.025, 2)
        width = rng.uniform(0.77, 0.83)
        for center, output in [(pos, target), (offset, other)]:
            measured = DEPTH * image(*(center + shift), width) + residual
            output.append((roll, measured, noise, near, far))
    # Equal passband totals. The contaminant supplies 15% of the summed light.
    fractions = np.array([0.15 - contrast, 0.15 + contrast])
    noise = 0.00065
    perturb = rng.normal(0, noise, 2)

    def bands(f):
        return DEPTH * f / f.mean() + perturb, noise, 1 - fractions, fractions

    blue_red_target = bands(1 - fractions)
    blue_red_other = bands(fractions)
    t = np.sort(rng.uniform(-15, 15, 12))
    sigma = rng.uniform(0.5, 2.0, len(t))
    v = 17 + rng.normal(size=len(t)) * sigma

    def rv(mass, lag=0):
        k = amplitude(PRIMARY, mass, ORBIT[0], ORBIT[2])
        return np.column_stack((t, v + k * template(t + lag, *ORBIT), sigma))

    binary = rv(0.15)
    quiet = rv(0.0)
    planet = rv(0.002)

    def evaluate(rolls=(), colour=None, visits=None):
        return inspect(rolls, colour, visits, ORBIT, 0.40)

    yield "planet", evaluate(target, blue_red_target, planet)
    yield "binary", evaluate(target, blue_red_target, binary)
    yield "blend", evaluate(other, blue_red_other, quiet)
    yield "binary_missing_RV", evaluate(target, blue_red_target)
    yield "binary_wrong_phase", evaluate(target, blue_red_target, rv(0.15, 1))
    yield "blend_one_roll", evaluate(other[:1], blue_red_other, quiet)
    yield "blend_no_colour", evaluate(other, None, quiet)
    yield "blend_and_massive_target", evaluate(other, blue_red_other, binary)
    yield "contradictory_rolls", evaluate([target[0], other[1]], None, quiet)
    yield "blend_wrong_colour", evaluate(other, blue_red_target, quiet)
    yield "binary_no_image", evaluate((), blue_red_target, binary)
    # An intentionally wrong association shared by both detector rolls
    # and both bands. RV visits are unavailable in this adversary.
    swapped = [(roll, y, err, b, a) for roll, y, err, a, b in target]
    depth, error, a, b = blue_red_target
    yield "planet_identity_swap", evaluate(swapped, (depth, error, b, a))

    anchors, plates = reference(reference_rng, angle, separation, origins)

    def checked(rolls, bands, visits, refs=anchors):
        return anchored(
            rolls,
            refs,
            plates,
            bands=bands,
            visits=visits,
            orbit=ORBIT,
            min_primary=0.4,
        )

    yield "normal_planet", checked(target, blue_red_target, planet)
    yield "normal_binary", checked(target, blue_red_target, binary)
    yield "normal_blend", checked(other, blue_red_other, quiet)
    broad = [(xy, mu, t, sp, 1.0, st) for xy, mu, t, sp, sm, st in anchors]
    for key, refs in (
        ("swap", anchors),
        ("swap_missing", [anchors[0], None]),
        ("swap_uncertain_motion", broad),
        ("swap_both", anchors[::-1]),
    ):
        yield key, checked(swapped, (depth, error, b, a), None, refs)
    yield (
        "wrong_reference_only",
        checked(target, blue_red_target, planet, anchors[::-1]),
    )


def experiment():
    rng = np.random.default_rng(SEED)
    reference_rng = np.random.default_rng(SEED + 1)
    guarded = defaultdict(Counter)
    counts = defaultdict(Counter)
    support = defaultdict(Counter)
    for separation in (0.12, 0.4, 1.0, 2.0):
        for snr in (6, 12, 24):
            for contrast in (0.0, 0.09):
                for _ in range(24):
                    for name, obs in scenes(
                        rng, separation, snr, contrast, reference_rng
                    ):
                        if "identity" in obs:
                            guarded[name][
                                obs["identity"]
                                if obs["action"] == "abstain"
                                else obs["action"]
                            ] += 1
                            continue
                        counts[name][obs["action"]] += 1
                        if name in ("binary", "planet", "blend"):
                            support[f"{name} {separation} px"][obs["action"]] += 1
    if inspect()["action"] != "open":
        raise AssertionError("missing data cannot justify an advisory")
    for scenario in ("binary_missing_RV", "blend_one_roll", "binary_no_image"):
        if counts[scenario]["inspect mass"] or counts[scenario]["inspect offset"]:
            raise AssertionError("abstention failed")
    return {
        "evidence": "synthetic development only",
        "seed": SEED,
        "scenes_per_scenario": sum(counts["planet"].values()),
        "white_depth_ppm": DEPTH * 1e6,
        "binary_K_km_s": round(amplitude(PRIMARY, 0.15, 4, 0.5), 3),
        "limit_K_km_s": round(amplitude(0.4, 0.08, 4, 0.5), 3),
        "decisions": counts,
        "after_astrometric_check": guarded,
        "by_separation": support,
    }


if __name__ == "__main__":
    print(json.dumps(experiment(), sort_keys=True, indent=2, allow_nan=False))
