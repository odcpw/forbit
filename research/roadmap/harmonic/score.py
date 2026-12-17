"""Run isolated predictions or recount anonymous results."""

import argparse
import hashlib
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from diagnostic import diagnose, decision

ARMS = ["untouched", "long", "short", "both", "faint", "offset"]
BANDS = [(2, 4), (5, 15), (16, 32), (33, 64)]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, doc):
    with path.open("x") as f:
        json.dump(doc, f, sort_keys=True, allow_nan=False, separators=(",", ":"))
        f.write("\n")


def read(path):
    return json.loads(path.read_bytes())


def check():
    seal = read(HERE / "lock.json")
    for file, sha in seal["sources"].items():
        if digest(HERE / file) != sha:
            raise ValueError("source changed")
    return seal


def measure(args):
    folder, token, expected = args
    if expected is None:
        return None
    if len(token) != 64 or not all(c in "0123456789abcdef" for c in token):
        raise ValueError("bad token")
    path = folder / f"{token}.npz"
    if digest(path) != expected:
        raise ValueError("packet changed")
    with np.load(path, allow_pickle=False) as f:
        return diagnose(f["time"], f["depth"], f["quarter"], *f["clock"])


def score(packet, jobs):
    check()
    receipt = read(packet / "receipt.json")
    tasks = read(packet / "tasks.json")
    if (
        receipt["lock"] != digest(HERE / "lock.json")
        or receipt["tasks"] != digest(packet / "tasks.json")
        or len(tasks) != 128 * len(ARMS)
    ):
        raise ValueError("wrong study")
    with ProcessPoolExecutor(jobs) as pool:
        votes = dict(
            zip(
                tasks,
                pool.map(measure, ((packet, k, v) for k, v in tasks.items())),
                strict=True,
            )
        )
    write(packet / "predictions.json", votes)
    print(
        json.dumps(
            {
                "receipt": digest(packet / "receipt.json"),
                "predictions": digest(packet / "predictions.json"),
            },
            indent=2,
        )
    )


def recount(rows):
    if len(rows) != 128:
        raise ValueError("wrong sample")
    counts, by_band = {}, []
    for arm in ARMS:
        c = Counter(decision(x[arm]) for x in rows)
        counts[arm] = dict(c, simple=c["repeat"] + c["extra"] + c["unresolved"])

    def recovered(x):
        return decision(x["short"]) == "repeat" and x["short"][0] == x["n"]

    def harm(x):
        return any(decision(x[a]) == "repeat" for a in ("long", "both", "offset"))

    for lo, hi in BANDS:
        block = [x for x in rows if lo <= x["n"] <= hi]
        if len(block) != 32:
            raise ValueError("unbalanced")
        by_band.append([lo, hi, sum(map(recovered, block)), sum(map(harm, block))])
    complete = [x for x in rows if all(x[a] is not None for a in ARMS)]
    n = len(complete)
    good = sum(map(recovered, rows))
    losses = sum(map(harm, rows))
    # Count any observed harm, even on partially supported hosts. No credit
    # for missing cases in recovery. Safety is conditional on adequate support.
    tail = float(binom.sf(good - 1, 128, 0.5))
    risk = float(binom.cdf(losses, n, 0.05))
    return dict(
        enrolled=128,
        complete=n,
        counts=counts,
        recovered=good,
        harm=losses,
        bands=by_band,
        recovery_tail=tail,
        risk_tail=risk,
        diagnostic_targets_met=bool(n >= 110 and tail <= 0.025 and risk <= 0.025),
        promoted=False,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--packet", type=Path)
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    if args.packet:
        score(args.packet, args.jobs)
    else:
        check()
        print(json.dumps(recount(read(HERE / "votes.json")), sort_keys=True, indent=2))
