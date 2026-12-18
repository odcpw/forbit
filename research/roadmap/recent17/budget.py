"""After reveal, bound an arbitrary eclipse by the star's entire catalogue light."""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calibrate import temporal
from spatial import NAMES, positions, read, require, seal, sha, visits


def bounds(work, measured):
    stars, _ = positions(work)
    flux = stars[0][1]
    output = {}
    for key, _, t, dt, width, centers, *_ in visits(work):
        # Use all good times only if no cadence was dropped for nonfinite flux.
        noise = read(HERE / "noise.json")[key]
        require(
            noise["missing"] == measured[key]["missing"] == 0
            and len(t) == noise["points"] + measured[key]["points"],
            "sampling",
        )
        ceilings = []
        for center in centers:
            _, w, _ = temporal(t, dt, center, width, np.array([0.0]))
            # sup w @ loss over 0 <= loss[i] <= flux at each sample.
            ceilings.append(round(float(flux * w.clip(min=0).sum()), 5))
        output[key] = ceilings
    return {"faint_eps": round(flux, 5), "max_eps": output}


def report(measured):
    levels = read(HERE / "noise.json")
    model = read(HERE / "spatial-lock.json")["visits"]
    limits = read(HERE / "budget.json")["max_eps"]
    require(
        measured.keys() == levels.keys() == model.keys() == limits.keys(),
        "missing sectors",
    )
    out = {}
    for phase in NAMES:
        ids = [k for k in model if model[k]["kind"] == phase]
        for j, clock in enumerate(("refit", "original")):
            above = [[], []]
            excess = []
            for key in ids:
                pair = measured[key]["depth_eps"][j]
                require(pair is not None, "missing comparison")
                for i, value in enumerate(pair):
                    if value > levels[key]["level_eps"][i]:
                        above[i].append(int(key))
                if pair[0] > limits[key][j]:
                    excess.append(int(key))
            out[f"{phase}_{clock}"] = {
                "visits": len(ids),
                "above_faint": above[0],
                "above_bright": above[1],
                "over_budget_faint": excess,
            }
    return out


if __name__ == "__main__":
    held = read(HERE / "measurements.json")
    require(
        read(HERE / "measurement-lock.json")
        == {"controls": sha(HERE / "noise.json"), "measurements": seal([held])},
        "reveal",
    )
    result = bounds(Path(sys.argv[1]), held) if len(sys.argv) > 1 else report(held)
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
