"""On real warps compare endpoint-matched rectilinear and orbit templates."""

import argparse
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from collect_fields import collect, sha
from orbits import DRAWS, bank, context, simulate
from reduction import add, choose, projection, reduce_frames

GROUPS = ("blank", "one_night", "swapped", "faint", "bright")
METHODS = ("orbit", "line")
THRESHOLD = 6.0
SEED = 730214
OFFSETS = np.stack(np.mgrid[-8:9, -8:9], axis=-1).reshape(-1, 2) * 0.5
TOLERANCE = 1.0


def index(locations, mask):
    n, height, width = mask.shape
    x, y = np.rint(locations).astype(int).transpose(2, 1, 0)
    inside = (x >= 0) & (x < width) & (y >= 0) & (y < height)
    indices = np.arange(n)[:, None] * height * width + np.where(
        inside, y * width + x, 0
    )
    return indices, (inside & mask.ravel()[indices]).all(axis=0)


def templates(paths, mask, pixels):
    # Translate local offsets using a single tangent plane.
    offsets = OFFSETS[None, :, None, :]
    pix = pixels(paths[:, None, :, :] + offsets).reshape(-1, 6, 2)
    return index(pix, mask)


def select_cell(paths, masks, pixels, diagnostics):
    # Choose a single search cell from coverage alone, before injecting any signal.
    shifts = np.stack(np.mgrid[-3:4, -3:4], axis=-1).reshape(-1, 2) * 4
    shift = shifts[None, :, None, :]
    both = []
    for path in paths:
        pix = pixels(path[:, None, :, :] + shift).reshape(-1, 6, 2)
        _, ok = index(pix, masks)
        both.append(ok)
    count = (both[0] & both[1]).reshape(-1, len(shifts)).sum(0)
    center = np.where((shifts == 0).all(1))[0][0]
    best = int(np.argmax(count))
    diagnostics["central_pilot_paths"] += int(count[center])
    diagnostics["selected_pilot_paths"] += int(count[best])
    return shifts[best] if count[best] > count[center] else shifts[center]


def search(nights):
    score = np.clip(nights, -6, 6).reshape(2, 3, -1).sum(1) / np.sqrt(3)
    weaker = score.min(0)
    best = int(weaker.argmax())
    return best if weaker[best] >= THRESHOLD else None


def measure(spec, frames, counts, diagnostics, seed):
    pixels = projection(spec["center"], frames)
    reduced = reduce_frames(frames)
    if reduced is None:
        return "insufficient_reference"
    residual, masks, weights, scale = reduced
    ctx = context([f[0] for f in frames], spec["center"])
    paths = bank(ctx)
    shift = select_cell(paths, masks, pixels, diagnostics)
    paths = [p + shift for p in paths]
    a, b = (templates(p, masks, pixels) for p in paths)
    survivors = np.flatnonzero(a[1] & b[1])
    diagnostics["proposed_per_model"] += len(a[1])
    diagnostics["supported_per_model"] += len(survivors)
    truth = simulate(ctx, seed, shift)
    _, true_valid = index(pixels(truth), masks)
    diagnostics["injected_geometries"] += len(truth)
    diagnostics["covered_geometries"] += int(true_valid.sum())
    diagnostics["max_flexure_mas"] = max(
        diagnostics["max_flexure_mas"],
        round(1000 * np.max(np.linalg.norm(paths[0] - paths[1], axis=-1))),
    )
    diagnostics["in_nominal_rate_range"] += int(
        (
            np.linalg.norm(truth[:, 0] - truth[:, -1], axis=-1)
            <= spec["rate"] * 24 * np.ptp(ctx[1])
        ).sum()
    )
    indices = [entry[0][:, survivors] for entry in (a, b)]
    predicted = [
        p[survivors // len(OFFSETS)] + OFFSETS[survivors % len(OFFSETS), None, :]
        for p in paths
    ]
    # Introduce motion during exposure using local angular rates from the same night.
    rates = np.empty_like(truth)
    for j in [0, 3]:
        rates[:, j : j + 3] = np.gradient(
            truth[:, j : j + 3], ctx[1][j : j + 3], axis=1
        )
    buf = np.zeros_like(residual)
    for group in GROUPS:
        for i in range(1 if group == "blank" else DRAWS):
            buf.fill(0)
            for j, frame in enumerate(frames):
                if group == "blank" or group == "one_night" and j >= 3:
                    continue
                src = (i + 1) % DRAWS if group == "swapped" and j >= 3 else i
                add(
                    buf,
                    j,
                    pixels(truth[src, j]),
                    pixels(truth[src, j] + rates[src, j] * frame[4] / 86400)
                    - pixels(truth[src, j]),
                    frame[3],
                    5 if group == "faint" else 8,
                )
            # Apply the same sky subtraction to the injected responses by linearity.
            buf *= masks
            buf -= weights * buf.sum(0)
            buf += residual
            buf /= scale[:, None, None]
            report = counts[group]
            report["cases"] += 1
            hits = []
            for model, data, pred in zip(METHODS, indices, predicted, strict=True):
                result = search(buf.ravel()[data]) if survivors.size else None
                if group in ("bright", "faint"):
                    err = np.linalg.norm(pred - truth[i], axis=-1).max(1)
                    supported = (err <= TOLERANCE).any()
                    ok = result is not None and err[result] <= TOLERANCE
                    hits.append(ok)
                    report[model + "_template"] += int(supported)
                    report[model + "_correct"] += int(ok)
                    report[model + "_wrong"] += int(result is not None and not ok)
                else:
                    report[model + "_alerts"] += int(result is not None)
            if hits:
                report["orbit_only"] += int(hits[0] and not hits[1])
                report["line_only"] += int(hits[1] and not hits[0])
    return "comparable" if len(survivors) else "no_common_path"


def study(root, specs, fields):
    counts = {group: Counter() for group in GROUPS}
    diag = Counter()
    frame_loss = Counter()
    field_status = Counter()
    for i, (spec, receipts) in enumerate(zip(specs, fields, strict=True)):
        frames = choose(root, spec, receipts, frame_loss)
        if not frames:
            status = "insufficient_cadence"
        else:
            status = measure(spec, frames, counts, diag, SEED + i)
        field_status[status] += 1
        print("Fields processed", i + 1, file=sys.stderr, flush=True)
    return {
        "fields": len(specs),
        "fields_by_status": field_status,
        "unusable_frames": frame_loss,
        "images": sum(bool(v) for f in fields for v in f),
        "bytes": sum(v["bytes"] for f in fields for v in f if v),
        "geometry": diag,
        "controls_and_injections": counts,
        "production_eligible": False,
        "blind_blocks": 0,
    }


def main(base, root):
    specs, fields = collect(base, root, False)
    result = study(root, specs, fields)
    result["receipts_sha256"] = sha((root / "receipts.json").read_bytes())
    result["nights"] = len({d for spec in specs for d in spec["dates"]})
    if result["nights"] != 2 * len(specs):
        raise ValueError("shared night")
    result["nominal_rate_groups"] = dict(Counter(str(spec["rate"]) for spec in specs))
    result["requested_frames"] = sum(len(spec["rows"]) for spec in specs)
    return result


if __name__ == "__main__":
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--root", type=Path, required=True)
    a = parser.parse_args()
    print(
        json.dumps(
            main(a.base.resolve(), a.root.resolve()),
            sort_keys=True,
            indent=2,
            allow_nan=False,
        )
    )
