"""Cross period choice with priority at identical per-round occupancy."""

import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "competing")]
from evaluate import ARMS, calls, correct, result
from priority import constrained, ranked

CELLS = ("cone_margin", "cone_value", "expanded_margin", "expanded_value")
METRICS = ("faint", "strong", "correct", "off_target", "unknown")
CAP, STRESS = 40, 32


def category(row, arm, m):
    if arm in ("faint", "strong") and correct(row, arm, m):
        return arm
    return "unknown" if arm in ("untouched", "offset") else "off_target"


def orders(rows, j):
    # Never use the intervention or its position in the round to rank a call.
    out = []
    for m in range(2):
        eligible = []
        for i, row in enumerate(rows):
            a = ARMS[(row["rotation"] + j) % len(ARMS)]
            t = row["arms"][a]
            if calls(t, m):
                eligible.append((i, a, t["tie"], result(t, m)))
        margin = sorted(
            range(len(eligible)),
            key=lambda k: (-eligible[k][3]["margin"], eligible[k][2]),
        )
        value = ranked([e[3]["features"] for e in eligible], [e[2] for e in eligible])
        tagged = [(i, a, category(rows[i], a, m)) for i, a, _, _ in eligible]
        out.extend([[tagged[k] for k in order] for order in (margin, value)])
    return out


def counts(chosen):
    c = Counter(key for _, _, key in chosen)
    c["correct"] = c["faint"] + c["strong"]
    if c["correct"] + c["off_target"] + c["unknown"] != len(chosen):
        raise ValueError("lost review")
    return {k: c[k] for k in METRICS}


def kept(rotation, cap, omit=None):
    # Removing a host can change the common size and the allowed swap count.
    items = [[(i, a, k) for i, a, k in cell if i != omit] for cell in rotation]
    limit = min(cap, *map(len, items))
    out = []
    for m in (0, 2):
        margin, value = items[m : m + 2]
        positions = {item[0]: j for j, item in enumerate(margin)}
        order = constrained(
            list(range(len(margin))), [positions[item[0]] for item in value], limit
        )
        if len(order) != limit or sum(j >= limit for j in order) > limit // 20:
            raise ValueError("over budget")
        out.extend((margin[:limit], [margin[j] for j in order]))
    return out


def total(rounds, cap, omit):
    joined = [[] for _ in CELLS]
    for rotation in rounds:
        for dest, src in zip(joined, kept(rotation, cap, omit), strict=True):
            dest.extend(src)
    return joined


def compare(cells):
    effects = {}
    for k in METRICS:
        a, b, c, d = [cell[k] for cell in cells]
        effects[k] = {
            "net": d - a,
            "generation": ((c - a) + (d - b)) / 2,
            "ranking": ((b - a) + (d - c)) / 2,
            "interaction": d - c - b + a,
        }
    return effects


def sensitivity(rounds, cap, hosts):
    # Delete a whole star, including every version and every queue entry.
    contrasts = []
    for i in range(hosts):
        groups = total(rounds, cap, i)
        old, new = counts(groups[0]), counts(groups[3])
        contrasts.append({k: new[k] - old[k] for k in METRICS})
    return {
        k: [min(c[k] for c in contrasts), max(c[k] for c in contrasts)] for k in METRICS
    }


def budget(rounds, cap, hosts):
    cells = []
    for m, chosen in enumerate(total(rounds, cap, None)):
        cells.append(
            {
                **counts(chosen),
                "occupied": len(chosen),
                "distinct_hosts": len({i for i, _, _ in chosen}),
                "off_target_hosts": len({i for i, _, k in chosen if k == "off_target"}),
                "off_target_by_arm": dict(
                    Counter(a for _, a, k in chosen if k == "off_target")
                ),
                "unknown_by_arm": dict(
                    Counter(a for _, a, k in chosen if k == "unknown")
                ),
                "waiting": sum(len(r[m]) for r in rounds) - len(chosen),
            }
        )
    schedule = []
    full = {"cone": [], "expanded": []}
    for r in rounds:
        used = kept(r, cap)
        k = len(used[0])
        full["cone"].extend(r[1][:k])
        full["expanded"].extend(r[3][:k])
        schedule.append(
            {
                "eligible": [len(r[0]), len(r[2])],
                "occupied": len(used[0]),
                "counts": [counts(cell) for cell in used],
                "priority_swaps": [
                    len(set(used[i + 1]) - set(used[i])) for i in (0, 2)
                ],
            }
        )
    return {
        "cap": cap,
        "rounds": schedule,
        "cells": dict(zip(CELLS, cells, strict=True)),
        "effects": compare(cells),
        "unrestricted": {key: counts(values) for key, values in full.items()},
        "delete_one_range": sensitivity(rounds, cap, hosts),
    }
