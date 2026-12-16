"""Post-trial single-control follow-up on original flux with one untouched later sector."""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NINE = HERE.parents[1] / "round-nine"
sys.path[:0] = [str(HERE), str(NINE / "trial"), str(NINE / "forecast")]
import predict as p
from archive10 import order, retrieve, sha
from common9 import save
from frozen import digest, load, require, seal
from prepare import exposure
from prepare10 import admitted
from record10 import report


def windows(u, y, clock):
    period, h, w = clock
    n = np.rint((u - h) / period)
    x = u - h - n * period
    changes = []
    for cycle in np.unique(n):
        central = (n == cycle) & (abs(x) < 0.4 * w)
        side = (n == cycle) & (abs(x) > w / 2 + p.D) & (abs(x) < 1.5 * w + 2 * p.D)
        a = side & (x < 0)
        b = side & (x > 0)
        if central.any() and a.sum() >= 2 and b.sum() >= 2:
            changes.append((y[a].mean() + y[b].mean()) / 2 - y[central].mean())
    return len(changes), int(sum(v > 0 for v in changes))


def check(t, y, u, v, clock):
    def matrices(x, z):
        period, h, w = clock
        phase = (x - h) / period
        n = np.rint(phase)
        offset = (phase - n) * period

        def profile(d):
            return p._shape(d[None, :], np.array([w]))[0]

        dip = profile(offset)
        half = dip + profile(period / 2 - abs(offset))
        odd = dip * (n.astype(int) % 2)
        theta = 2 * np.pi * phase
        return p._contrasts(
            x,
            np.vstack(
                [
                    -z,
                    dip,
                    half,
                    odd,
                    dip - odd,
                    np.cos(theta),
                    np.sin(theta),
                    np.cos(2 * theta),
                    np.sin(2 * theta),
                ]
            ),
        )

    g, n = matrices(t, y)
    f, k = matrices(u, v)
    value = {"noise": 0.0}
    for name, cols in (
        ("repeat", [1]),
        ("half", [2]),
        ("alternating", [3, 4]),
        ("wave", [5, 6, 7, 8]),
        ("vanish", [1]),
    ):
        idx = np.array([cols])
        before, mu = p._evidence(g, n, idx)
        future = f
        if name == "vanish":
            future = f.copy()
            future[1, :] = future[:, 1] = 0.0
        after, _ = p._evidence(g + future, n + k, idx)
        value[name] = float(after[0] - before[0])
        if name == "repeat":
            positive = mu[0, 0] > 0
    require(np.isfinite(list(value.values())).all(), "nonfinite score")
    repeat = value.pop("repeat")
    coverage, dips = windows(u, v, clock)
    # An alternating model contains the repeating signal at equal depths.
    # A strong recurrence can remain indistinguishable from that extension.
    recurring = (
        positive
        and dips >= 2
        and repeat - max(value[r] for r in ("noise", "vanish", "wave")) >= np.log(20)
    )
    clear = positive and dips >= 2 and repeat - max(value.values()) >= np.log(20)
    return {
        "covered": int(coverage >= 2),
        "two_dips": int(dips >= 2),
        "over_noise": int(repeat >= np.log(20)),
        "over_vanish": int(repeat - value["vanish"] >= np.log(20)),
        "recurring": int(recurring),
        "also_beats_aliases": int(clear),
    }


def run(root, online):
    require(report(HERE) == load(HERE / "result.json"), "trial drift")
    work = root / "blind"
    extra = root / "continuation"
    if online:
        (extra / "fits").mkdir(parents=True, exist_ok=True)
    lock = load(HERE / "lock.json")
    pred = load(root / "anonymous/predictions.json")
    require(seal(lock, pred) == load(HERE / "seal.json"), "different predictions")
    rows, _ = admitted(work)
    require(digest([[c, k] for c, k, *_ in rows]) == lock["roster"], "different roster")
    names = {k: fs for c, k, fs in order(work)}
    counts = Counter()
    receipts = {}
    group = []
    for (c, k, t, y), key in zip(rows, load(root / "draws.json"), strict=True):
        tag = sha(f"{key}/1".encode())[:32]
        pair, keep, _ = pred[tag]
        if not keep:
            continue
        group.append((tag, c, k, t, y, pair))
    assignments = {}
    for line in (HERE / "decisions.jsonl").read_text().splitlines():
        (_, _, truth, tags), _ = json.loads(line)
        assignments[tags[1]] = truth[0][0], tags[2]
    cases = load(root / "anonymous/cases.json")
    require(digest(cases) == lock["cases"] and len(group) == 23, "different sample")
    for tag, c, k, t, y, pair in group:
        period, original = assignments[tag]
        path = root / "anonymous/inputs" / (original + ".npz")
        require(sha(path.read_bytes()) == cases[original], "different control")
        with np.load(path, allow_pickle=False) as doc:
            require(
                np.array_equal(doc["t"], t) and np.array_equal(doc["y"], y),
                "time or flux changed",
            )
        other = [x for x in pair if abs(x[0] / period - 1) > 0.001]
        require(len(other) == 1, "ambiguous primary")
        first = exposure(
            work / "fits" / names[k][0],
            c,
            k,
            sha((work / "fits" / names[k][0]).read_bytes()),
        )
        name = names[k][2]
        require(not (work / "fits" / name).exists(), "third visit already used here")
        dest = extra / "fits" / name
        h = (
            retrieve((extra, (c + 2, k, name)))
            if online
            else sha(dest.read_bytes())
            if dest.exists()
            else None
        )
        receipts[tag] = h
        counts["enrolled"] += 1
        if not h:
            continue
        counts["received"] += 1
        result = exposure(dest, c + 2, k, h)
        if result is None:
            continue
        u, v = result
        u = u - first[0][0]
        require(t[-1] < u[0], "overlap")
        counts["usable"] += 1
        counts.update(check(t, y, u, v, other[0]))
    if online:
        save(extra / "hashes.json", receipts)
    require(receipts == load(extra / "hashes.json"), "receipt drift")
    return {
        "counts": counts,
        "receipts": digest(receipts),
        "production_eligible": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    require(
        not args.root.resolve().is_relative_to(HERE.parents[2]), "use private directory"
    )
    result = run(args.root, args.fetch)
    if args.fetch:
        save(args.root / "continuation/result.json", result)
    else:
        require(result == load(HERE / "continuation.json"), "changed result")
    print(result)
