"""Paired development study. No new blind sample and no deployment gate."""

import argparse
import csv
import json
import os
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EIGHT = HERE.parents[1] / "round-eight/transfer"
sys.path[:0] = [str(HERE), str(EIGHT)]
from support import D, digest, load, possible, require, sha, verify
from uncertainty import compare, corrupt

# isort: split
from standalone import votes

COLUMNS = (
    "pair_id",
    "baseline",
    "support_initial",
    "support_combined",
    "combined",
    "fixed",
    "propagated",
    "timing",
)


def previous():
    verify()
    with (EIGHT / "votes.tsv").open() as f:
        return {
            r["pair_id"]: r["single_votes"][1] + r["pair_votes"][1]
            for r in csv.DictReader(f, delimiter="\t")
        }


def measure(job):
    folder, key, expected, old = job
    path = folder / (key + ".npz")
    require(sha(path.read_bytes()) == expected, "wrong packet")
    with np.load(path, allow_pickle=False) as data:
        t = data["t"]
        first, second = data["first"], data["second"]
        n = int(data["n"])
        scenes = np.stack(
            [
                data["single"],
                data["pair"],
                np.r_[data["pair"][:n], data["shifted_late"]],
            ]
        )
    require(n >= 820 and n <= len(t) and np.min(np.diff(t)) > 0.98 * D, "wrong clock")
    initial = possible(t[:n], first, second)[1]
    if n == len(t):
        return key, "unavailable", initial, initial, old, "-", "-", "-"
    require(t[n] - t[n - 1] > 4 * max(first[2], second[2]), "event straddles visits")
    combined = possible(t, first, second)[1]
    exact = "".join(str(int(votes(t, s, first, second)["guarded"])) for s in scenes[:2])
    clocks = compare(t, scenes, n, first, corrupt(key, second))
    fixed, propagated, timing = ["".join(map(str, row)) for row in clocks]
    return (
        key,
        ("short" if t[n] < 365 else "long"),
        initial,
        combined,
        exact,
        fixed,
        propagated,
        timing,
    )


def summarize(ledger, old):
    require(
        len(ledger) == len(old) == 1050 and [r[0] for r in ledger] == sorted(old),
        "wrong hosts",
    )
    strata = defaultdict(Counter)
    origins = defaultdict(Counter)
    for key, group, initial, combined, exact, fixed, propagated, timing in ledger:
        ok = {"00", "01", "10", "11"}
        require(
            exact in ok
            and (initial == "eligible" or old[key] == "00")
            and (combined == "eligible" or exact == "00"),
            "vote without event support",
        )
        require(
            initial in ("primary", "eligible", "second_clock", "comparison_phases")
            and combined
            in ("primary", "eligible", "second_clock", "comparison_phases"),
            "invalid coverage",
        )
        if group == "unavailable":
            require(
                initial == combined
                and exact == old[key]
                and fixed == propagated == timing == "-",
                "different fallback",
            )
        else:
            require(
                group in ("short", "long")
                and all(
                    len(x) == 3 and set(x) <= set("0123")
                    for x in (fixed, propagated, timing)
                ),
                "bad update",
            )
        for row in (strata["all"], strata[group], origins[initial]):
            row["hosts"] += 1
            row["reobserved"] += int(group != "unavailable")
            row["initial_support"] += int(initial == "eligible")
            row["combined_support"] += int(combined == "eligible")
            row["support_gained"] += int(
                combined == "eligible" and initial != "eligible"
            )
            row["support_lost"] += int(combined != "eligible" and initial == "eligible")
            row["new_recovery_without_initial_support"] += int(
                exact == "01" and initial != "eligible"
            )
            row["gains"] += int(exact == "01" and old[key] != "01")
            row["losses"] += int(exact != "01" and old[key] == "01")
            for method, bits in [
                ("initial", old[key]),
                ("combined", exact),
                ("fixed", fixed),
                ("propagated", propagated),
                ("timing", timing),
            ]:
                if bits == "-":
                    continue
                row[method + "_recoveries"] += int(bits[:2] == "01")
                row[method + "_single_alerts"] += int(bits[0] != "0")
                if method in ("fixed", "propagated", "timing"):
                    row[method + "_shifted_recoveries"] += int(
                        bits[0] == "0" and bits[2] == "1"
                    )
                    row[method + "_pair_half"] += int(bits[1] == "2")
                    row[method + "_pair_double"] += int(bits[1] == "3")
                row[method + "_pair_nominal"] += int(bits[1] == "1")
            if group != "unavailable":
                row["propagation_gains"] += int(
                    propagated[:2] == "01" and fixed[:2] != "01"
                )
                row["propagation_losses"] += int(
                    propagated[:2] != "01" and fixed[:2] == "01"
                )
    parent = load(EIGHT / "support.json")["totals"]["guarded"]
    require(
        {k: v["hosts"] for k, v in origins.items()} == parent
        and strata["all"]["initial_recoveries"] == 572,
        "wrong original coverage",
    )
    return {
        "by_baseline": strata,
        "by_initial_support": origins,
        "ledger": digest(ledger),
        "production_eligible": False,
    }


def run(packet, output, workers):
    data = load(packet / "cases.json")
    old = previous()
    require(old.keys() == data["cases"].keys(), "missing input")
    tasks = [(packet, k, data["cases"][k], old[k]) for k in sorted(old)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(measure, tasks, chunksize=8))
    summary = summarize(rows, old)
    output.mkdir(parents=True, exist_ok=True)
    with (output / "results.tsv").open("x") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(rows)
    summary["archive"] = digest(data)
    summary["disposition"] = data["disposition"]
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps(summary["by_baseline"]["all"], indent=2))


def audit(folder):
    with (folder / "results.tsv").open() as f:
        r = csv.reader(f, delimiter="\t")
        require(tuple(next(r)) == COLUMNS, "header")
        summary = summarize(list(r), previous())
    stored = load(folder / "summary.json")
    require(
        all(stored[k] == value for k, value in summary.items()), "wrong paired result"
    )
    require(
        sum(stored["disposition"].values()) == 1050
        and stored["disposition"]["used"]
        == summary["by_baseline"]["all"]["reobserved"],
        "wrong observation count",
    )
    print("Verified 1,050 paired sector extensions including unmatched stars.")


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser()
    parser.add_argument("--packet", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    if args.packet:
        require(
            args.output is not None
            and not args.output.resolve().is_relative_to(HERE.parents[2]),
            "private staging required",
        )
        run(args.packet, args.output, args.workers)
    else:
        audit(HERE)
