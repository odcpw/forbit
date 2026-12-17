"""Paired utility and attribution at fixed clocks and fixed review capacity."""

import sys
from collections import Counter
from itertools import combinations
from math import comb, log
from pathlib import Path

from scipy.special import betaincinv

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "rivals"), str(HERE.parent / "lattice")]
import allocation
import compare
from score_rivals import TESTS as PRIOR
from score_uncertainty import TESTS

N = compare.N
held = compare.holds


def holds(t, active=TESTS):
    return held(t, active)


def coalition(bundles):
    """Count resolved hosts once per subset. Average over orders analytically."""
    live = [[t for t in group if compare.calls(t, 1)] for group in bundles]
    live = [group for group in live if group]
    values = {}
    k = len(TESTS)
    for size in range(k + 1):
        for subset in combinations(TESTS, size):
            values[frozenset(subset)] = sum(
                all(held(t, subset) for t in group) for group in live
            )
    credit = {}
    for test in TESTS:
        credit[test] = sum(
            (values[s | {test}] - value) / (k * comb(k - 1, len(s)))
            for s, value in values.items()
            if test not in s
        )
    total = values[frozenset(TESTS)]
    if abs(sum(credit.values()) - total) > 1e-9:
        raise ValueError("overlapping holds double counted")
    previous = values[frozenset(PRIOR)]
    return {
        "before": len(live),
        "cleared": total,
        "after": len(live) - total,
        "previous_after": len(live) - previous,
        "newly_cleared": total - previous,
        "subsets": {
            "+".join(n for n in TESTS if n in s): v for s, v in values.items() if s
        },
        "credit": credit,
    }


def upper(x, alpha):
    # Hoeffding's lower-tail comparison requires x <= N*p - 1.
    if x == N:
        return 1.0
    return max((x + 1) / N, float(betaincinv(x + 1, N - x, 1 - alpha)))


def interval(wins, losses):
    # Joint coverage by a union bound over the four one-sided errors.
    tail = 0.05 / 4
    return [
        1 - upper(N - wins, tail) - upper(losses, tail),
        upper(wins, tail) + upper(N - losses, tail) - 1,
    ]


def queued(previous, report):
    chosen = [[], []]
    for i, rd in enumerate(report["rounds"]):
        size = rd["occupied"]
        cells = allocation.kept(allocation.orders(previous, i), size)
        for dest, items in zip(chosen, cells[2:], strict=True):
            if len(items) != size:
                raise ValueError("review size changed")
            dest.extend(items)
    return {
        k: allocation.counts(items)
        for k, items in zip(("margin", "value"), chosen, strict=True)
    }


def measure(rows, real, stress, out):
    # Called outside the six-test settings. The frozen default is the
    # previous policy even though the cards carry all six diagnostics.
    previous = compare.filtered(rows)

    def extra(r, a):
        t = r["arms"][a]
        return compare.calls(t, 1) and not holds(t)

    def control(r):
        return any(extra(r, a) for a in ("pure", "variable"))

    changes = Counter()
    for r, p in zip(rows, previous, strict=True):
        old = any(compare.calls(p["arms"][a], 1) for a in ("pure", "variable"))
        cleared = old and not control(r)
        lost = any(
            compare.correct(p, a, 1) and holds(r["arms"][a])
            for a in ("faint", "strong")
        )
        changes[cleared, lost] += 1
    wins, losses = changes[True, False], changes[False, True]
    overlap = changes[True, True]
    c, s = out["controls"], out["challenges"]
    if c["newly_cleared"] != wins + overlap:
        raise ValueError("inconsistent ordinary controls")
    additional = s["newly_cleared"]
    return {
        "ordinary_only": wins,
        "loss_only": losses,
        "both": overlap,
        "neither": changes[False, False],
        "net": (wins - losses) / N,
        "net_interval": interval(wins, losses),
        "harm_upper": upper(c["after"], 0.025),
        "stress_increment_log_e": additional * log(1.5) + s["after"] * log(0.5),
        "previous_correct": {
            a: sum(compare.correct(r, a, 1) for r in previous)
            for a in ("faint", "strong")
        },
        "previous_calls": {
            arm: sum(compare.calls(t, 1) and not held(t, PRIOR) for t in tracks)
            for arm, tracks in groups(rows, real, stress)
        },
        "previous_queue": {k: queued(previous, out[k]) for k in ("budget", "stress")},
    }


def groups(rows, real, stress):
    for a in compare.ARMS:
        yield a, [r["arms"][a] for r in rows]
    for a in compare.CHALLENGES:
        yield a, [r["track"] for r in stress if r["group"].split("/")[0] == a]
    for a in sorted({r["group"] for r in real}):
        yield a, [r["track"] for r in real if r["group"] == a]
