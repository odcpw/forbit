"""Post-readout diagnosis of the locked trial. No refitting, selection or revised score."""

import argparse
import hashlib
import hmac
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prepare import HERE, commitment, digest, inject, load, require, write
from score import flagged, strong


class Witness:
    """Record the simulator's secondary phase and ratio without changing its draw."""

    def __init__(self, seed):
        rng = np.random.default_rng(seed)
        self.uniform = rng.uniform
        self.draw = rng.choice
        self.choices = []

    def choice(self, values):
        x = self.draw(values)
        self.choices.append(x)
        return x


def symmetry(w):
    receipt = load(HERE / "seal.json")["receipt"]
    require(
        commitment(w) == load(HERE / "lock.json")
        and digest(w / "answers.json") == receipt["answers"]
        and digest(w / "packet/tasks.json") == receipt["tasks"],
        "wrong packet",
    )
    tasks = load(w / "packet/tasks.json")
    seed = (w / "draw.bin").read_bytes()
    exact = []
    for i, (host, _, p, ids) in enumerate(load(w / "answers.json")):
        if len(ids) != 3 or p is None:
            continue
        draw = int(
            hmac.new(seed, ("draw/" + host).encode(), hashlib.sha256).hexdigest(), 16
        )

        def curve(token):
            path = w / "packet" / (token + ".npy")
            require(digest(path) == tasks[token], "changed curve")
            return np.load(path, allow_pickle=False)

        t, y = curve(ids[0])
        rng = Witness(draw)
        period, a, b = inject(t, rng)
        require(
            p == period
            and np.array_equal(curve(ids[2]), np.stack((t, y * (1 - a - b)))),
            "injection mismatch",
        )
        if rng.choices == [0.5, 1.0]:
            # Independent numerical check on a whole cycle and the actual observation grid.
            grid = np.r_[t, np.arange(4096) * p / 4096]
            _, a, b = inject(np.r_[grid, grid + p / 2], np.random.default_rng(draw))
            x, z = np.split(a + b, 2)
            np.testing.assert_allclose(x, z, rtol=0, atol=1e-12)
            exact.append(i)
    return exact


def losses(rows):
    measured = [v for v in rows if v is not None]
    require(all(not v["hit"] or v["available"] for v in measured), "missing winner")
    return dict(
        missing=len(rows) - len(measured),
        absent=sum(not v["available"] for v in measured),
        lost=sum(v["available"] and not v["hit"] for v in measured),
        matched=sum(v["hit"] for v in measured),
        half=sum(v["half"] for v in measured),
        strong=sum(strong(v) for v in measured),
        strong_misses=sum(strong(v) and not v["hit"] for v in measured),
        strong_half=sum(strong(v) and v["half"] for v in measured),
        strong_half_guarded=sum(
            strong(v) and v["gap"] >= 5 and v["half"] for v in measured
        ),
        strong_without_reference=sum(
            strong(v) and not v["available"] for v in measured
        ),
    )


def explain(rows, indices):
    main = [r["fit"] for r in rows if r["group"] == "main"]
    control = {i: r["votes"] for i, r in enumerate(rows) if r["group"] == "controls"}
    matched = [v for v in control.values() if all(x is not None for x in v)]
    require(
        len(set(indices)) == len(indices) and set(indices) <= control.keys(),
        "symmetry index",
    )
    return dict(
        primary=losses(main),
        single=losses([v[1] for v in control.values()]),
        double=losses([v[2] for v in control.values()]),
        symmetric=losses([control[i][2] for i in indices]),
        paired=dict(
            complete=len(matched),
            introduced=sum(flagged(d) and not flagged(s) for _, s, d in matched),
            persisted=sum(flagged(d) and flagged(s) for _, s, d in matched),
            vanished=sum(not flagged(d) and flagged(s) for _, s, d in matched),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--private", type=Path)
    args = parser.parse_args()
    if args.private:
        write(HERE / "symmetric.json", symmetry(args.private))
    print(
        json.dumps(
            explain(load(HERE / "votes.json"), load(HERE / "symmetric.json")), indent=2
        )
    )
