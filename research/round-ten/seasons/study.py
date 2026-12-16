"""Replay the original sealed proposals on the spent Round 9 visit archive."""

import argparse
import csv
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NINE = HERE.parents[1] / "round-nine/trial"
sys.path[:0] = [str(HERE), str(NINE)]
from common9 import digest, load, save, seal, validate_inputs
from ledger import append, open_db, private, visits
from orbit import D, fit, interval, require


def ingest(phase, root, path):
    lock, cases = validate_inputs(root)
    proposals = load(root / "predictions.json")
    require(
        set(proposals) == set(cases)
        and seal(lock, proposals) == load(NINE / "sealed.json"),
        "unverified predictions",
    )
    first = phase == "early"
    db = open_db(path, create=first)
    with db:
        for token, (_, pair, _) in proposals.items():
            if pair:
                append(
                    db,
                    token,
                    root / ("early" if first else "future") / (token + ".npz"),
                    pair if first else None,
                    cases[token][int(not first)],
                )
        print(
            phase,
            "cumulative visits and timings",
            *[
                db.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
                for table in ("visit", "timing")
            ],
            flush=True,
        )


def sample():
    # Assignment labels are loaded only for disclosure and scoring.
    from results import EMPTY, evaluate

    require(evaluate(NINE) == load(NINE / "result.json"), "unverified earlier record")
    for line in (NINE / "pairs.jsonl").read_text().splitlines():
        (sector, _, truth, tokens), packet = json.loads(line)
        for k, (token, (_, b, _, _)) in enumerate(zip(tokens, packet, strict=True)):
            if k == 0 and b:
                # Pair alignment follows the original detected periods, fixed across stages.
                yield token, "pair", b, sorted(truth), digest(b), sector
            elif k and b != EMPTY:
                yield (
                    token,
                    ("", "single", "untouched", "binary")[k],
                    None,
                    None,
                    b,
                    sector,
                )


PREDICTION = ["p", "h", "period90", "day65_90", "day120_90"]
COLUMNS = ["case", "slot", "early", "later", "covered_later"] + [
    f"{stage}_{key}" for stage in ("early", "updated") for key in PREDICTION
]


def encode(clock, state):
    if state is None:
        return ["-"] * len(PREDICTION)
    p, h, _ = clock
    pd, p90 = interval(state)
    hd, _ = interval(state, 0)
    values = [p + pd, h + hd, p90]
    for day in (65, 120):
        cycle = round((day - h - hd) / (p + pd))
        values.append(interval(state, cycle)[1])
    return [f"{x:.9f}" for x in values]


def report(path, folder):

    private(folder)
    folder.mkdir()
    db = open_db(path)
    records = {k: json.loads(v) for k, v in db.execute("SELECT * FROM proposal")}
    samples = list(sample())
    require(
        set(records) == {r[0] for r in samples}
        and db.execute("SELECT count(*) FROM visit").fetchone() == (2 * len(records),),
        "partial replay",
    )
    with (folder / "results.tsv").open("x") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        for token, _, pair, _, digest_pair, _ in samples:
            require(digest(records[token]) == digest_pair, "changed clock")
            for i in (0, 1):
                a = visits(db, token, i, 1, 1)
                b = visits(db, token, i, 2, 2)
                state = fit(a)
                row = [token, i, len(a), len(b)]
                if pair:
                    supported = None
                    if state is not None:
                        supported = 0
                        for j, z, v, _ in b:
                            mean, radius = interval(state, j, v)
                            supported += int(abs(z * D - mean) <= radius)
                    row.append("-" if supported is None else supported)
                    row += encode(pair[i], state)
                    row += encode(pair[i], fit(a + b))
                else:
                    row += ["-"] * (1 + 2 * len(PREDICTION))
                writer.writerow(row)
    save(folder / "summary.json", summarize(folder))


def median(x):
    return round(float(np.median(x)), 3)


def errors(tracks, day):
    """Compare a predicted conjunction near day with the nearest planted event."""
    for (p, h, p90, t65, t120), (q, e, _) in tracks:
        center = h + round((day - h) / p) * p
        yield (
            abs(p - q),
            abs(math.remainder(center - e, q)),
            p90,
            t65 if day == 65 else t120,
        )


def performance(tracks, day):
    period, delay, pr, tr = map(np.asarray, zip(*errors(tracks, day), strict=True))
    out = {"median_minutes": median(delay * 1440)}
    if tr[0] is not None:
        out["median_radius90_minutes"] = median(tr * 1440)
        out["within_time90"] = int(np.sum(delay <= tr))
    if day == 65:
        out["median_period_seconds"] = median(period * 86400)
        if pr[0] is not None:
            out["median_period_radius90_seconds"] = median(pr * 86400)
            out["within_period90"] = int(np.sum(period <= pr))
    return out


def score(tracks, day):
    # Worst miss for each host. Preserve dependence across its two clocks.
    values = [max(dp / pr, dt / tr) for dp, dt, pr, tr in errors(tracks, day)]
    return np.asarray(values).reshape(-1, 2).max(axis=1)


def transfer(metrics, calibration):
    mask = np.asarray(calibration)
    train = np.sort(score(metrics["early"], 65)[mask])
    rank = math.ceil(0.9 * (len(train) + 1))
    factor = train[rank - 1]
    out = {
        "trained": len(train),
        "rank": rank,
        "multiplier": round(float(factor), 6),
        "checked": int(sum(~mask)),
    }
    for key, day in [("early", 65), ("early", 120), ("updated", 120)]:
        values = score(metrics[key], day)[~mask]
        out[f"{key}_{day}"] = {
            "raw": int(sum(values <= 1)),
            "scaled": int(sum(values <= factor)),
        }
    return out


def summarize(folder):
    from results import hit

    with (folder / "results.tsv").open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(reader.fieldnames == COLUMNS, "unexpected columns")
        records = list(reader)
    samples = list(sample())
    require(len(records) == len(samples) * 2, "incomplete tracks")
    metrics = {name: [] for name in ("proposal", "early", "updated")}
    flags = []
    tight = []
    calibration = []
    groups = {}
    late_hits = late_total = 0
    for k, (token, kind, pair, truth, _, sector) in enumerate(samples):
        rows = records[2 * k : 2 * k + 2]
        for i, r in enumerate(rows):
            require(
                (r["case"], r["slot"]) == (token, str(i))
                and None not in r
                and all(r[name].isdigit() for name in ("early", "later")),
                "invalid record",
            )
        before = [int(r["early"]) for r in rows]
        after = [int(r["early"]) + int(r["later"]) for r in rows]
        group = groups.setdefault(
            kind, {"proposals": 0, "both_early": 0, "both_updated": 0}
        )
        group["proposals"] += 1
        group["both_early"] += int(min(before) >= 3)
        group["both_updated"] += int(min(after) >= 3)
        if not pair:
            require(
                all(all(r[key] == "-" for key in COLUMNS[4:]) for r in rows),
                "private controls",
            )
            continue
        fitted = {
            "proposal": [(p, h, None, None, None) for p, h, _ in pair],
            "early": [],
            "updated": [],
        }
        for i, r in enumerate(rows):
            for stage, n in (("early", before[i]), ("updated", after[i])):
                values = [r[f"{stage}_{x}"] for x in PREDICTION]
                if n < 3:
                    require(all(v == "-" for v in values), "unexpected fit")
                    fitted[stage].append(fitted["proposal"][i])
                else:
                    x = list(map(float, values))
                    require(
                        all(math.isfinite(v) for v in x) and min(x[0], *x[2:]) > 0,
                        "missing fit",
                    )
                    fitted[stage].append(x)
            if before[i] >= 3:
                hits = int(r["covered_later"])
                require(0 <= hits <= int(r["later"]), "invalid coverage")
                late_hits += hits
                late_total += int(r["later"])
            else:
                require(r["covered_later"] == "-", "unexpected coverage")
        flags.append(
            [
                hit([(p, h, pair[i][2]) for i, (p, h, *_) in enumerate(clocks)], truth)
                for clocks in fitted.values()
            ]
        )
        # A secondary scheduling question with a five-minute tolerance.
        tight.append(
            [
                hit(
                    [(p, h, pair[i][2]) for i, (p, h, *_) in enumerate(clocks)],
                    [(p, h, 10 / 1440) for p, h, w in truth],
                )
                for clocks in fitted.values()
            ]
        )
        if min(before) >= 3:
            # Freeze the subset and assignment across all stages, including any aliases.
            calibration.append(sector in (14, 17, 20))
            order = sorted([0, 1], key=lambda i: pair[i][0])
            for name, clocks in fitted.items():
                metrics[name].extend(
                    zip([clocks[i] for i in order], truth, strict=True)
                )
    initial, early, updated = np.asarray(flags, dtype=bool).T

    def change(values, baseline=initial):
        return {
            "correct": int(values.sum()),
            "gains": int(sum(values & ~baseline)),
            "losses": int(sum(baseline & ~values)),
        }

    seed5, early5, updated5 = np.asarray(tight, dtype=bool).T
    return {
        "five_minutes": {
            "proposal": int(seed5.sum()),
            "early": change(early5, seed5),
            "updated": change(updated5, seed5),
        },
        "study": "development only",
        "sets": groups,
        "assessed_clocks": len(metrics["early"]),
        "new_event_coverage": [late_hits, late_total],
        "correct_original": int(initial.sum()),
        "early": change(early),
        "updated": change(updated),
        "interval_transfer": transfer(metrics, calibration),
        "common_sample": {
            k: {str(day): performance(v, day) for day in (65, 120)}
            for k, v in metrics.items()
        },
    }


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["early", "later", "report"], nargs="?")
    parser.add_argument("paths", type=Path, nargs="*")
    args = parser.parse_args()
    if args.stage is None:
        require(summarize(HERE) == load(HERE / "summary.json"), "different result")
        print("Verified paired timing estimates and calibration counts.")
    elif args.stage == "report":
        report(*args.paths)
    else:
        ingest(args.stage, *args.paths)
