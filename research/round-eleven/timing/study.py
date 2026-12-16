"""Forecast once, commit a digest, then acquire and measure one untouched sector."""

import argparse
import json
import os
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.stats import binomtest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from visits import BASE, download, load, private, require, roster, sha, write

# isort: split
from prepare import exposure

from clocks import DAY, early, later


def digest(data):
    return sha(json.dumps(data, sort_keys=True, allow_nan=False).encode())


def sources():
    files = [HERE / x for x in ["Protocol.md", "clocks.py", "visits.py", "study.py"]]
    files += [
        BASE / x
        for x in [
            "round-nine/trial/prepare.py",
            "round-eight/transfer/spoc.py",
            "round-ten/seasons/orbit.py",
            "round-six/transit/enroll.py",
        ]
    ]
    return {str(p.relative_to(BASE)): sha(p.read_bytes()) for p in files}


def forecast(task):
    work, ((_, s, tic, names), first, second) = task
    if not second:
        return None
    segments = [
        exposure(work / "fits" / names[i], s + i, tic, h)
        for i, h in enumerate([first, second])
    ]
    if any(v is None for v in segments):
        return None
    return early(segments)


def reference(task):
    work, (_, s, tic, names), h = task
    if not h:
        return ["missing", None]
    path = work / "fits" / names[2]
    visit = exposure(path, s + 2, tic, h)
    if visit is None:
        return ["sampling", None]
    with fits.open(path, memmap=False) as doc:
        tab = doc[1].data
        t, y = tab["TIME"].astype(float), tab["PDCSAP_FLUX"].astype(float)
        use = np.isfinite(t + y) & (tab["QUALITY"] == 0) & (y > 0)
        t, y = t[use], y[use]
        require(np.diff(t).min() > 0, "late cadence")
        ref = later(visit, t, y / np.median(y) - 1)
    return ["measured" if ref else "no_event", ref]


def seal(work, roster_rows, predictions):
    return {
        "sources": sources(),
        "roster": sha((work / "roster.json").read_bytes()),
        "enrolled": dict(Counter(row[0][0] for row in roster_rows)),
        "predictions": digest(predictions),
        "early_usable": sum(v is not None for v in predictions),
    }


def compare(group, prediction, late):
    """One public decision per star. Do not release sky positions or raw clocks."""
    status, ref = late
    row = {
        "group": group,
        "reference": status,
        "early_events": prediction[2] if prediction else None,
    }
    if ref is not None:
        p, t, error = ref
        row["formal_minutes"] = error
        if prediction is not None:
            require(t > prediction[3], "forecast overlaps event")
            for label, (q, h) in zip(("box", "refit"), prediction[:2], strict=True):
                delta = h + round((t - h) / q) * q - t
                row[label] = [abs(q / p - 1), abs(delta) * DAY]
    return row


def summary(rows):
    def count(group):
        def hit(r, k):
            return k in r and r[k][0] <= 0.01 and r[k][1] <= 5

        def paired(r):
            return all(k in r and r[k][0] <= 0.01 for k in ("box", "refit"))

        a, b = np.array([[hit(r, "box"), hit(r, "refit")] for r in group]).T
        g, l = int((~a & b).sum()), int((a & ~b).sum())
        data = [r for r in group if paired(r)]
        return {
            "n": len(group),
            "early_usable": sum(r["early_events"] is not None for r in group),
            "refitted": sum((r["early_events"] or 0) >= 3 for r in group),
            "late": dict(Counter(r["reference"] for r in group)),
            "box": int(a.sum()),
            "refit": int(b.sum()),
            "gains": g,
            "losses": l,
            "paired_p": float(binomtest(g, g + l).pvalue) if g + l else 1.0,
            "period_agreement": len(data),
            "median_minutes": {
                k: float(np.median([r[k][1] for r in data])) for k in ("box", "refit")
            }
            if data
            else None,
        }

    groups = {
        g: count([r for r in rows if r["group"] == g])
        for g in sorted({r["group"] for r in rows})
    }
    return {
        "all": count(rows),
        "groups": groups,
        "rows": digest(rows),
        "production_eligible": False,
    }


def check():
    lock = load(HERE / "seal.json")
    rows = load(HERE / "events.json")
    counts = summary(rows)
    require(
        lock["sources"] == sources()
        and lock["enrolled"] == dict(Counter(r["group"] for r in rows))
        and counts["all"]["early_usable"] == lock["early_usable"],
        "changed sample or method",
    )
    for r in rows:
        available = r["early_events"] is not None and r["reference"] == "measured"
        require(("refit" in r) == ("box" in r) == available, "missing comparison")
        if available:
            require(
                np.all(np.asarray([r["box"], r["refit"]]) >= 0)
                and 0 <= r["formal_minutes"] <= 2,
                "invalid measurement",
            )
            if r["early_events"] < 3:
                require(r["box"] == r["refit"], "changed fallback")
    require(counts == load(HERE / "result.json")["counts"], "changed counts")
    print("Verified held-out real-event decisions.", counts["all"])


def run(work, action, workers):
    private(work)
    entries = roster(work)
    selected = [row[0] for row in entries]
    if action in ("forecast", "replay"):
        if action == "forecast":
            require(
                not any((work / "fits" / r[3][2]).exists() for r in selected),
                "later data already present",
            )
        with ProcessPoolExecutor(max_workers=workers) as pool:
            preds = list(pool.map(forecast, ((work, row) for row in entries)))
        if action == "forecast":
            write(work / "predictions.json", preds)
            write(work / "seal.json", seal(work, entries, preds))
            print("Sealed", len(preds), "forecasts.")
            return
    else:
        preds = load(work / "predictions.json")
    require(
        seal(work, entries, preds) == load(HERE / "seal.json"), "uncommitted forecasts"
    )
    if action == "collect":
        require(not (work / "later.json").exists(), "already collected")
        write(work / "later.json", download(work, selected, 2))
        return
    hashes = load(work / "later.json")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        refs = list(
            pool.map(
                reference, ((work, r, h) for r, h in zip(selected, hashes, strict=True))
            )
        )
    rows = [compare(r[0], p, f) for r, p, f in zip(selected, preds, refs, strict=True)]
    result = {
        "files": digest(hashes),
        "references": digest(refs),
        "counts": summary(rows),
    }
    if action == "replay":
        require(
            result == load(HERE / "result.json") and rows == load(HERE / "events.json"),
            "replay differs",
        )
    else:
        write(work / "references.json", refs)
        write(work / "events.json", rows)
        write(work / "result.json", result)
    print(result["counts"]["all"])


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action",
        choices=("check", "forecast", "collect", "measure", "replay"),
        nargs="?",
        default="check",
    )
    parser.add_argument("root", type=Path, nargs="?")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    if args.action == "check":
        check()
    else:
        if args.root is None:
            parser.error("private directory required")
        run(args.root.resolve(), args.action, args.workers)
