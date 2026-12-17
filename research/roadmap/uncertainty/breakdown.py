"""Post-reveal only. Separate original light from the last simulated component."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT), str(ROOT.parent / "rivals")]
import audit
import compare
import diagnosis
import increment
import shortguard
from bind import read, sha
from study import check


def paired(work, tasks, token, other):
    def load(k):
        path = work / "packet" / (k + ".npz")
        if sha(path) != tasks[k]:
            raise ValueError("changed observation")
        with np.load(path, allow_pickle=False) as f:
            return f["t"], f["y"], f["q"]

    t, y, q = load(token)
    day, base, quarters = load(other)
    if not np.array_equal(t, day, equal_nan=True) or not np.array_equal(q, quarters):
        raise ValueError("different exposures")
    keep = np.isfinite(t + y) & (y > 0)
    t, y, base, q = (z[keep] for z in (t, y, base, q))
    scale = np.empty_like(y)
    for label in np.unique(q):
        scale[q == label] = np.median(y[q == label])
    return t, 1e6 * (1 - y / scale), 1e6 * (base - y) / scale, q


def run(work):
    check()
    receipt = read(ROOT / "receipt.json")
    expected = {
        "answers.json": receipt["answers"],
        "packet/tasks.json": receipt["tasks"],
        "forecasts.json": read(ROOT / "seal.json")["forecasts.json"],
        "real/keb.csv": read(ROOT / "references.json")["catalogues"]["keb.csv"],
        "selection.json": read(ROOT / "enrollment.json")["inputs"]["selection.json"],
    }
    if (
        any(sha(work / k) != v for k, v in expected.items())
        or sha(audit.PUBLIC) != read(ROOT / "join.json")["votes"]
    ):
        raise ValueError("changed study")
    with (work / "real/keb.csv").open() as f:
        entries = list(
            csv.DictReader(x.removeprefix("#") for x in f if not x.startswith("##"))
        )
    hosts = read(work / "selection.json")
    predictions = read(work / "forecasts.json")
    tasks = read(work / "packet/tasks.json")
    ranks = {k: i for i, k in enumerate(sorted(tasks))}
    rows = list(map(json.loads, audit.PUBLIC.read_bytes().splitlines()))[: compare.N]
    result = []
    for i, (row, a) in enumerate(zip(rows, read(work / "answers.json"), strict=True)):
        for arm in ("pure", "variable", "faint", "strong"):
            track = row["arms"][arm]
            control = arm in ("pure", "variable")
            if not compare.calls(track, 1):
                continue
            if control:
                if increment.holds(track):
                    continue
            elif not (compare.correct(row, arm, 1) and increment.holds(track)):
                continue
            token = a["tokens"][arm]
            if track["tie"] != ranks[token]:
                raise ValueError("wrong track")
            before = "untouched" if control else "pure"
            t, y, delta, q = paired(work, tasks, token, a["tokens"][before])
            trial, fit = diagnosis.selected(predictions[token])
            record = {"row": i, "arm": arm, "before": before, "n": fit["n"]}
            if control:
                p = trial["period"]
                step = a["p"] / a["n"]
                m = round(p / step)
                record.update(
                    known_short=any(
                        r["KIC"] == hosts[i]
                        and float(r["period"] or 0) > 0
                        and abs(p / fit["n"] / float(r["period"]) - 1) <= 0.0002
                        for r in entries
                    ),
                    width_ratio=trial["duration"] / a["width"],
                    nearest=m,
                    slip_widths=(p - m * step) / a["width"],
                )
            for label, use in (("early", q <= 11), ("late", q > 11)):
                block = t[use], y[use], delta[use], q[use]
                record[label] = diagnosis.attribution.decompose(
                    *block, trial, fit, label
                )
                if control:
                    scores = {}
                    for j in (m, track["rivals"]["short"]["divisor"]):
                        best, _ = shortguard._best(
                            t[use], y[use], q[use], trial, fit["n"], [j]
                        )
                        scores[str(j)] = (
                            {"z": best[0], "events": len(best[2])}
                            if best is not None
                            else None
                        )
                    record[label + "_scores"] = scores
            result.append(record)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("work", type=Path)
    print(
        json.dumps(
            run(parser.parse_args().work), indent=2, sort_keys=True, allow_nan=False
        )
    )
