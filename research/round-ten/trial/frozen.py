"""Immutable inputs and the design check shared by both sides of the trial."""

import sys
from pathlib import Path

from scipy.stats import binom

HERE = Path(__file__).resolve().parent
NINE = HERE.parents[1] / "round-nine"
sys.path.insert(0, str(NINE / "trial"))
from archive10 import START
from common9 import digest, load, require, sha

PER_GROUP = 150
N = PER_GROUP * len(START)
EMPTY = digest([])


def limits(n):
    # One-sided 2.5% binomial tails on the far side of the null mean.
    return (
        int(binom.isf(0.025, n, 0.005)) + 1,
        int(binom.ppf(0.025, n, 0.01)) - 1,
        int(binom.ppf(0.025, n, 0.02)) - 1,
    )


def floor():
    failure = 0.0
    for n, count in ((N, 1), (N - PER_GROUP, len(START))):
        a, b, c = limits(n)
        failure += count * (
            binom.cdf(a - 1, n, 0.022) + binom.sf(b, n, 0.0003) + binom.sf(c, n, 0.003)
        )
    return float(max(0.0, 1 - failure))


def methods():
    root = HERE.parents[2]
    prior = NINE / "trial/lock.json"
    files = load(prior)["methods"]
    require(
        all(sha((root / p).read_bytes()) == h for p, h in files.items()),
        "prior source drift",
    )
    paths = [
        prior,
        *[
            HERE / p
            for p in (
                "Protocol.md",
                "archive10.py",
                "frozen.py",
                "prepare10.py",
                "search10.py",
                "record10.py",
                "rotation10.py",
            )
        ],
    ]
    return {**files, **{str(p.relative_to(root)): sha(p.read_bytes()) for p in paths}}


def seal(lock, predictions):
    return {
        "lock": digest(lock),
        "votes": digest(
            {
                k: [digest(pair), tied, free]
                for k, (pair, tied, free) in predictions.items()
            }
        ),
    }
