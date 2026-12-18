"""Post-study check of fixed directions over all period offsets. No late flux."""

import json
import sys
from collections import Counter
from dataclasses import replace
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from contrast import BIN, LIMIT, OFFSETS, Model, bins, design
from visits import arrays, load, require, sha, verify


def extreme(t, model, pivot, direction, basis, sigma, minimize):
    """Extreme projection of one continuously shifted train of integrated boxes."""
    lo, hi = min(OFFSETS), max(OFFSETS)
    core, edge = (model.width - BIN) / 2, (model.width + BIN) / 2
    require(0 <= core < edge and 2 * edge < model.period * (1 + lo), "box overlap")
    require(np.all(np.diff(t) > 0), "time order")
    weights = basis.residual(direction) / sigma
    # Invert the moving center at each end of the visit and offset range.
    ends = [
        pivot + (x - pivot) / (1 + e)
        for x in (t[0] - edge, t[-1] + edge)
        for e in (lo, hi)
    ]
    offsets, jumps = [np.array([lo, hi])], [np.zeros(2)]
    for phase, depth in ((0.0, model.first), (model.phase, max(0, model.second))):
        if depth == 0:
            continue
        first = int(np.floor((min(ends) - model.epoch) / model.period - phase))
        last = int(np.ceil((max(ends) - model.epoch) / model.period - phase))
        for k in range(first, last + 1):
            center = model.epoch + (k + phase) * model.period
            speed = center - pivot
            if speed == 0:
                continue
            bounds = sorted([center + speed * e for e in (lo, hi)])
            left, right = np.searchsorted(
                t, [bounds[0] - edge - 1e-9, bounds[1] + edge + 1e-9]
            )
            if right == left:
                continue
            align = (t[left:right] - center) / speed
            slope = weights[left:right] * depth * abs(speed) / BIN
            for x, sign in ((-edge, 1), (-core, -1), (core, -1), (edge, 1)):
                offsets.append(align + x / abs(speed))
                jumps.append(sign * slope)

    def direct(e):
        shifted = replace(
            model,
            period=model.period * (1 + e),
            epoch=model.epoch + (model.epoch - pivot) * e,
        )
        return float(direction @ (basis.residual(shifted.predict(t)) / sigma))

    eps = np.concatenate(offsets)
    order = np.argsort(eps)
    eps = eps[order]
    slopes = np.cumsum(np.concatenate(jumps)[order], dtype=np.longdouble)
    keep = (eps >= lo) & (eps <= hi)
    x = eps[keep]
    scores = direct(lo) + np.r_[0, np.cumsum(np.diff(x) * slopes[keep][:-1])]
    j = np.argmin(scores) if minimize else np.argmax(scores)
    witness = direct(float(x[j]))
    require(np.isclose(witness, scores[j], rtol=1e-8, atol=1e-6), "extreme replay")
    grid = [direct(e) for e in OFFSETS]
    interp = np.interp(OFFSETS, x, np.asarray(scores, dtype=float))
    require(np.allclose(grid, interp, rtol=1e-8, atol=1e-6), "sweep replay")
    return witness


def audit(packet):
    requests, forecasts = verify(packet, "plan")
    require(
        sha(packet / "designs.json") == load(HERE / "choice.json")["designs"], "designs"
    )
    require(
        sha(packet.parent / "key.json") == load(HERE / "schedule.json")["key"], "groups"
    )
    designs = load(packet / "designs.json")
    times = dict(arrays(packet, "times"))
    result = {}
    for group, tokens, _ in load(packet.parent / "key.json").values():
        for arm, token in enumerate(tokens):
            label = (
                ("unchanged", "one_dip", "two_dips")[arm]
                if group == "controls"
                else "real"
            )
            count = result.setdefault(label, Counter())
            count["enrolled"] += 1
            choices = [r["robust"] for r in designs[token]]
            i = int(
                len(choices) == 2
                and all(choices)
                and choices[1]["gap"] > choices[0]["upper"] + 1e-8
            )
            info = choices[i]
            if info is None or info["gap"] < LIMIT:
                continue
            count["decided"] += 1
            t, f = times[requests[token][i]], forecasts[token]
            restored, u, basis = design(t, f, True)
            require(restored == info, "direction drift")
            b = bins(t)[0] - f["origin"]
            low, high = [
                extreme(b, Model(**m), f["pivot"], u, basis, f["sigma"], j == 0)
                for j, m in enumerate(f["pair"])
            ]
            high = max(0.0, high)
            # Use a small buffer so a numerical tie cannot count as a reversal.
            count["winner_reversal"] += int(low < info["mid"] - 1e-6)
            count["rival_reversal"] += int(high > info["mid"] + 1e-6)
            count["overlap"] += int(low < high - 1e-6)
            count["gap_at_least_limit"] += int(low - high >= LIMIT + 1e-6)
            count["both_margins"] += int(
                min(low - info["mid"], info["mid"] - high) >= LIMIT / 2 + 1e-6
            )
    require(sum(c["enrolled"] for c in result.values()) == len(requests), "membership")
    return result


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1])), sort_keys=True, indent=2))
