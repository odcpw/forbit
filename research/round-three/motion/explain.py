"""Post-score decomposition. Run after the reveal. No decision is changed."""

from collections import Counter, defaultdict
import json
import numpy as np
from scipy.ndimage import map_coordinates
from bank import prediction, ARMS, tile_cache, HALF
from experiment import load, PRIVATE, sha


def decompose():
    meta = load("commit")["data"]
    pred = load("predictions")["pred"]
    truth = load("reveal")["truth"]
    counts = defaultdict(lambda: defaultdict(Counter))
    for key, v in truth.items():
        if not v["level"]:
            continue
        target = np.array(v["track"])
        state = meta[key]["meta"]
        args = (state["jd"], np.array(state["xy"]), np.array(state["mu"]))
        p = PRIVATE / (key + ".npy")
        if sha(p) != meta[key]["sha"]:
            raise ValueError("changed image")
        cube = np.load(p, allow_pickle=False)
        path = prediction(*args, "fixed") - np.array(state["base"])
        for arm in ARMS:
            if arm == "physics":
                trial, (axis, ratio) = prediction(*args, "jacobian")
                if not np.allclose(path, trial - state["base"], atol=1e-8, rtol=0):
                    raise ValueError("different center")
            elif arm == "ensemble":
                axis, ratio = prediction(*args, "bank")
            else:
                axis, ratio = (1.0, 0.0), 1.0 if arm == "circle" else 3.0
            angle = int(np.rint(np.degrees(np.arctan2(axis[1], axis[0])) / 10)) % 18
            dx, dy = tile_cache(arm, angle, int(np.rint(ratio * 2)))
            close = np.all(
                (dx - target[:, 0:1]) ** 2 + (dy - target[:, 1:2]) ** 2 <= 9, axis=0
            )
            peak = pred[key][arm]
            if not np.any(close):
                reason = "out_of_bank"
            else:
                support = np.stack(
                    [
                        map_coordinates(
                            frame,
                            [dy[close] + y + HALF, dx[close] + x + HALF],
                            order=1,
                            cval=np.nan,
                        )
                        for (x, y), frame in zip(path, cube, strict=True)
                    ]
                )
                if not np.isfinite(support).all(axis=0).any():
                    reason = "masked"
                elif peak["accept"] and np.all(
                    np.linalg.norm(peak["offset"] - target, axis=1) <= 3
                ):
                    reason = "recovered"
                else:
                    strong = (np.clip(support, -6, 6).sum(axis=0) / 2 >= 5.5) & (
                        (support > 1.8).sum(axis=0) >= 3
                    )
                    reason = "superseded" if strong.any() else "too_weak"
            for g in (v["kind"], v["kind"] + "_" + str(v["level"])):
                counts[g][arm][reason] += 1
    summary = load("summary")["groups"]
    for group, results in counts.items():
        for arm, r in results.items():
            if (
                sum(r.values()) != summary[group][arm]["planted"]
                or r["recovered"] != summary[group][arm]["recovered"]
            ):
                raise RuntimeError("unresolved decomposition")
    return counts


if __name__ == "__main__":
    print(json.dumps(decompose(), sort_keys=True, indent=2))
