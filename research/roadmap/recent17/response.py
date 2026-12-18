"""Diagnose the frozen timing sensitivity by refitting unit signals, without flux."""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import windows


def replay(work):
    record = windows.read(HERE / "windows.json")
    spec = windows.read(work / "ephemeris.json")
    windows.require(spec["clipped_fit"] and len(spec["predictions"]) == 20, "clock set")
    output = {}
    for sector, t, cadence in windows.timings(work):
        for index, key in enumerate(("primary", "secondary")):
            visit = record[str(sector)][key]
            if visit is None or visit["gain_range"] is None:
                continue
            h, p = spec["predictions"][0]
            delay = spec["phase"] if index else 0.0
            w = spec["widths"][index]
            center = h + p * (delay + np.rint((np.median(t) - h) / p - delay))
            j = (center - h) / p
            c = spec["variance"]
            sigma = np.sqrt(
                np.array([1, j])
                @ np.array(
                    [[c["epoch_var"], c["cross"]], [c["cross"], c["period_var"]]]
                )
                @ np.array([1, j])
            )
            shifts = [
                (epoch + delay * period - center + period / 2) % period - period / 2
                for epoch, period in spec["predictions"]
            ] + [-2 * sigma, 2 * sigma]
            x = t[abs(t - center) <= 1.6 * w] - center
            offsets = x[:, None] + np.arange(-4, 5) * cadence / 9

            def shape(dx, offsets=offsets, w=w):
                return np.clip(3 - 5 * abs(offsets - dx) / w, 0, 1).mean(axis=1)

            # Directly fit a constant, slope and the fixed signal. The last
            # coefficient must agree with the original residual projection.
            design = np.column_stack([np.ones(len(x)), x, shape(0)])
            values = np.column_stack([shape(s) for s in shifts])
            fitted, _, rank, _ = np.linalg.lstsq(design, values, rcond=None)
            gains = fitted[-1]
            windows.require(
                rank == 3
                and np.allclose(
                    [gains.min(), gains.max()], visit["gain_range"], atol=0.000501
                ),
                "response mismatch",
            )
            windows.require(sum(abs(x) <= w / 2) == visit["in_core"], "sample count")
            output[str(sector)] = {
                "kind": key,
                "search": round(float(gains[1]), 3),
                "omit_min": round(float(min(gains[2:19])), 3),
                "clipped": round(float(gains[19]), 3),
                "formal_min": round(float(min(gains[-2:])), 3),
            }
    windows.require(
        len(output)
        == sum(
            r["usable"] for k, r in windows.summary(record).items() if k != "sectors"
        ),
        "coverage",
    )
    return output


if __name__ == "__main__":
    print(json.dumps(replay(Path(sys.argv[1])), indent=2, sort_keys=True))
