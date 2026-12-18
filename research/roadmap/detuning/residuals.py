"""Operator-only counterfactual after the reveal. Never used for ranking."""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "rivals"), str(HERE.parent / "joint17")]
import diagnosis
import model
import pairs
import ratio
import results
from trial import bind, scope, settings


def inspect(work):
    if bind.read(HERE / "join.json") != results.assess.join():
        raise ValueError("missing verified reveal")
    if bind.receipt(work) != bind.read(HERE / "receipt.json"):
        raise ValueError("assignment changed")
    if (
        bind.sha(work / "forecasts.json")
        != bind.read(HERE / "seal.json")["forecasts.json"]
    ):
        raise ValueError("forecast changed")
    forecasts = bind.read(work / "forecasts.json")
    tasks = bind.read(work / "packet/tasks.json")
    seed = (work / "seed").read_bytes()
    roster = bind.read(work / "selection.json")

    def token(i, arm):
        return pairs.key(seed, f"token/{arm}/{roster[i]}")

    def data(i, arm):
        tok = token(i, arm)
        path = work / "packet" / (tok + ".npz")
        if bind.sha(path) != tasks[tok]:
            raise ValueError("changed series")
        with np.load(path, allow_pickle=False) as arrays:
            return tuple(arrays[s] for s in ("t", "y", "q"))

    def remove(i, arm):
        t, y0, q = data(i, "untouched")
        t1, y, q1 = data(i, arm)
        if not np.array_equal(t, t1) or not np.array_equal(q, q1):
            raise ValueError("different observations")

        # Replay the same generator. Capture the unit profiles to identify
        # the exact simulated component, without duplicating the random draws.
        templates = []
        render = pairs.inject.render

        def record(*args):
            profile, scale = render(*args)
            templates.append(profile)
            return profile, scale

        with settings(pairs.inject, render=record):
            scenes = {name: z for name, z, _ in pairs.simulate(t, seed, roster[i])}
        signal = scenes[arm]
        np.testing.assert_array_equal(y0 * (1 - signal), y)
        design = np.column_stack(templates[:3])
        amps, _, rank, _ = np.linalg.lstsq(design, signal, rcond=None)
        if rank != 3:
            raise ValueError("unknown component scale")
        np.testing.assert_allclose(design @ amps, signal, atol=1e-13, rtol=0)
        loss = y0 * amps[1] * templates[1]
        good = np.isfinite(t + y) & (y > 0)
        t, q, y, loss = (s[good] for s in (t, q, y, loss))
        for quarter in np.unique(q):
            keep = q == quarter
            scale = np.median(y[keep])
            y[keep] /= scale
            loss[keep] /= scale

        # Keep the fitted shape and the original per-block noise floor.
        # Vary the clock and width only in the labelled diagnostics.
        depth = (1 - y) * 1e6
        p = forecasts[token(i, arm)]
        trial, fit = diagnosis.selected(p)

        residual = depth - 1e6 * loss
        flat = (signal - amps[1] * templates[1])[good] * 1e6

        def score(period, epoch, width, n, series=residual):
            z, retained, limits = [], [], []
            for key, keep in (("early", q <= 11), ("late", q > 11)):
                noise = model._noise(t[keep], depth[keep], q[keep])
                events = model.Events(
                    t[keep],
                    series[keep],
                    q[keep],
                    period,
                    epoch,
                    width,
                    n,
                )
                block = events.fit(fit["shape"], noise)
                z.append(block["z"])
                limits.append(block["timing_bound"] / block["sigma"])
                retained.append(block["extra"] / fit[key]["extra"])
            support = min(z) >= 3 or (
                min(z) >= 1.25 and sum(z) >= 3.5 * np.sqrt(2) and sum(z) > sum(limits)
            )
            return {
                "retained": retained,
                "z": z,
                "support": bool(support),
            }

        truth = bind.read(work / "challenges.json")[token(i, arm)]
        return {
            "addition": round(float(amps[2] / amps[0]), 6),
            "same_divisor": truth["n"] == fit["n"],
            "selected": score(
                trial["period"], trial["epoch"], trial["duration"] * 24 / 24, fit["n"]
            ),
            "assigned_clock": score(
                truth["p"], truth["h"], trial["duration"] * 24 / 24, truth["n"]
            ),
            "flat_at_assigned_geometry": score(
                truth["p"], truth["h"], truth["width"], truth["n"], flat
            ),
            "assigned_clock_and_width": score(
                truth["p"], truth["h"], truth["width"], truth["n"]
            ),
        }

    out = {}
    for i, arm in (
        (134, "drift"),
        (304, "drift"),
        (203, "drift_plus"),
        (217, "drift_plus"),
    ):
        out[f"{arm}/{i}"] = remove(i, arm)

    # The only co-centered flag at a supplied clock. Check the same windows
    # on the unaltered background without claiming a physical interpretation.
    i = 368
    a = bind.read(work / "challenges.json")[token(i, "twins")]
    clock = {"period": a["p"], "epoch": a["h"], "duration": a["width"]}
    for name in ("twins", "untouched"):
        info = ratio.assess(
            *diagnosis.series(work, token(i, name), tasks), clock, {"n": 2}, {}
        )
        out[f"{name}/{i}"] = {
            "resolved": info["resolved"],
            "quarters": [info[b]["quarters"] for b in ("early", "late")],
            "opposite_quarters": [
                info[b]["opposite_quarters"] for b in ("early", "late")
            ],
        }
    return out


if __name__ == "__main__":
    with scope(), settings(results.assess, HERE=HERE, PUBLIC=HERE / "votes.jsonl"):
        print(json.dumps(inspect(Path(sys.argv[1])), indent=2, allow_nan=False))
