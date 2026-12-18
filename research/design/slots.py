"""Retired synthetic review ledger. Classify timing errors after the verdict."""

import argparse
import csv
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import experiment as ex


def category(label, period):
    if label["kind"] != "target":
        return label["kind"]
    if ex.challenge.score(label, period):
        return "correct"
    ratio = period / label["period"]
    if 0.99 < ratio < 1.01:
        return "near"
    if any(math.isclose(ratio, f, rel_tol=0.002) for f in (0.5, 2)):
        return "harmonic"
    return "other"


def report(workers):
    seed = bytes.fromhex((HERE / "retired-seed.hex").read_text())
    ex.require(ex.digest(seed) == ex.seal("seed"), "seed mismatch")
    plans = ex.simulate(seed, workers)
    ex.require(ex.digest(ex.encode(plans)) == ex.seal("plans"), "plan mismatch")
    forecasts = ex.simulate(seed, workers, plans)
    ex.require(ex.digest(ex.encode(forecasts)) == ex.seal("forecast"), "rank mismatch")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["queue", *ex.ARMS])
    for q in range(ex.QUEUES):
        candidates = []
        for i in range(q * ex.SIZE, (q + 1) * ex.SIZE):
            key, label = ex.population.truth(seed, i)
            row = forecasts[key]
            if row:
                candidates.append((key, category(label, row["period"]), row["ranks"]))

        def winner(a):
            if not candidates:
                return "empty"
            return min(candidates, key=lambda c: (-c[2][a], c[0]))[1]

        writer.writerow([q + 1, *map(winner, ex.ARMS)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    report(parser.parse_args().workers)
