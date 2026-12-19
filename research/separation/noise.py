"""Post-score, paired decomposition of sensitivity loss on the same 576 fields."""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from transfer import N, background, c, design, detector, require


def one(job):
    root, key, seed, i, original = job
    grid, measured, uncertainty = background(root, key)
    name, inputs = c.observation(seed, i)
    t, cube, err, xy, offsets, p, w = inputs
    _, a, b = np.intersect1d(np.floor(t / c.DT).astype(int), grid, return_indices=True)
    require([name, len(a)] == original[:2], "unmatched exposure")
    x = measured[b] - np.median(measured[b], axis=0)
    sigma = np.hypot(err[a], uncertainty[b])
    shuffle = c.base.rng(seed, i, "residual permutation").permutation(len(a))

    def estimate(values, noise):
        return [
            name,
            len(a),
            detector.forecast(t[a], values, noise, xy, offsets[a], p, w),
        ]

    rows = {
        "original": [name, len(t), detector.forecast(*inputs)],
        "gaps": estimate(cube[a], err[a]),
        "error_only": estimate(cube[a], sigma),
        "permuted": estimate(
            cube[a] + x[shuffle], np.hypot(err[a], uncertainty[b][shuffle])
        ),
        "observed": estimate(cube[a] + x, sigma),
    }
    require(rows["observed"] == original, "transfer does not reproduce")
    return rows


def run(root):
    tags = dict(
        line.split()[::-1] for line in (HERE / "seals.sha256").read_text().splitlines()
    )
    seed = bytes.fromhex((HERE / "retired-transfer.hex").read_text())
    records = sys.stdin.buffer.read()
    raw = (HERE / "transfer-forecasts.json").read_bytes()
    for k, data in (("seed", seed), ("roster", records), ("forecasts", raw)):
        require(c.base.digest(data) == tags["transfer-" + k], "wrong input")
    keys = json.loads(records)
    forecasts = json.loads(raw)
    indices = design(seed)
    require(len(keys) == N, "invalid roster")
    inputs = [
        (root, k, seed, i, row)
        for k, i, row in zip(keys, indices, forecasts, strict=True)
    ]
    with ProcessPoolExecutor(4) as pool:
        rows = list(pool.map(one, inputs))
    # Match adjacent scenarios by host, including cases where the net hides reversals.
    report = {}
    last = None
    labels = [c.draw(seed, i)[1] for i in indices]
    for scenario in rows[0]:
        counts = {}
        current = {}
        for arm in c.ARMS:
            tags = [
                c.outcome(label, row[scenario][2][arm])
                for label, row in zip(labels, rows, strict=True)
            ]
            current[arm] = np.array(tags) == "correct"
            counts[arm] = {
                k: tags.count(k) for k in ("correct", "wrong_phase", "neighbor", "null")
            }
            if last is not None:
                counts[arm]["lost"] = int(sum(last[arm] & ~current[arm]))
                counts[arm]["gained"] = int(sum(current[arm] & ~last[arm]))
        last = current
        report[scenario] = counts
    return report


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2))
