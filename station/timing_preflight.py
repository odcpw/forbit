"""Check a future paired trial before freezing the roster or acquiring test data.

Example: python station/timing_preflight.py --gain 0.05 --loss 0.01
Both rates are hypothetical fractions of *all* confirmed hosts. Never estimate
them from the holdout under consideration. Run on the intended station.
"""

import argparse
import json
import math
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np
from common import DATA, DB, HERE, fb
from scipy.stats import binom


def power(n, gain, loss, alpha):
    """Average exact conditional sign-test power over discordant-host counts."""
    d = np.arange(n + 1)
    # For each number of changes, the smallest passing number of gains.
    required = binom.isf(alpha, d, 0.5) + 1
    return float(
        binom.pmf(d, n, gain + loss) @ binom.sf(required - 1, d, gain / (gain + loss))
    )


def assess(policy, roster, prior, gain, loss, target):
    if not (0 <= loss < gain and gain + loss <= 1 and 0 < target < 1):
        raise ValueError("Specify prospective gain > loss and total ≤ 1")
    reserve = {v["kepid"]: v for v in roster if v["reserved"]}
    if (
        len({v["kepid"] for v in roster}) != len(roster)
        or Counter(v["koi_disposition"] for v in reserve.values()) != policy["cohorts"]
        or any(v.get("matched_to", k) not in reserve for k, v in reserve.items())
    ):
        raise ValueError("Unexpected roster or split")
    hosts = {k for k, v in reserve.items() if v["koi_disposition"] == policy["primary"]}
    alpha = policy["alpha"]
    floor = math.ceil(-math.log2(alpha))
    tests = {}
    for name, subset in [("confirmed", hosts), ("unscreened", hosts - prior)]:
        n = len(subset)
        p = power(n, gain, loss, alpha)
        tests[name] = dict(hosts=n, possible=n >= floor, optimistic_power=p)
    return dict(
        minimum_unanimous_gains=floor,
        tests=tests,
        gain=gain,
        loss=loss,
        target=target,
        sufficient=all(
            t["possible"] and t["optimistic_power"] >= target for t in tests.values()
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--policy", type=Path, default=HERE / "benchmark/holdout.json")
    parser.add_argument("--gain", type=float, required=True)
    parser.add_argument("--loss", type=float, required=True)
    parser.add_argument("--power", type=float, default=0.8)
    args = parser.parse_args()
    policy = json.loads(args.policy.read_bytes())
    roster = fb.read(DATA / "panel" / (policy["manifest"] + ".json"))["controls"]
    with closing(sqlite3.connect(f"file:{DB}?mode=ro", uri=True)) as c:
        prior = {
            str(k)
            for (k,) in c.execute("select distinct kic from screens where trials>0")
        }
    result = assess(policy, roster, prior, args.gain, args.loss, args.power)
    print(json.dumps(result, indent=2))
    if not result["sufficient"]:
        raise SystemExit(
            "Underpowered before coverage exclusions. Reserve more independent hosts."
        )


if __name__ == "__main__":
    main()
