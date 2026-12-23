"""Commit unopened SPOC visits, then reveal once into a research-only scorecard."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import json
import os
import re
import sys

import astropy
import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE / "forward"))
import transits as tr
from spoc import require, retrieve, load, sha, write

DEPENDENCIES = [
    "forward/transits.py",
    "round-eleven/timing/clocks.py",
    "round-ten/seasons/orbit.py",
    "round-eight/transfer/spoc.py",
    "physical/periods.py",
    "joint/clocks.py",
    "design/rivals.py",
    "reserve23/reserve.py",
    "reserve23/enroll.py",
    "reserve23/inventory.py",
    "reserve23/Protocol.md",
]


def identity(d):
    return sha(json.dumps(d, sort_keys=True, allow_nan=False).encode())


def protocol():
    return dict(
        roster=tr.digest(HERE / "roster.json"),
        software={p: tr.digest(BASE / p) for p in DEPENDENCIES},
        versions=dict(
            python=sys.version.split()[0],
            numpy=np.__version__,
            scipy=scipy.__version__,
            astropy=astropy.__version__,
        ),
    )


def targets():
    data = load(HERE / "roster.json")["targets"]
    require(
        0 < len(data) <= 24 and len({r["tic"] for r in data}) == len(data),
        "duplicate or oversized selection",
    )
    for row in data:
        require(
            len(row["sectors"]) == 2 and row["sectors"][1] - row["sectors"][0] >= 12,
            "not separate sectors",
        )
        require(
            row["phase_count"]
            == min(8, int(row["period"] * 24 / (2.6 * row["hours"])))
            >= 2,
            "phase count",
        )
        for s, name in zip(row["sectors"], row["products"], strict=True):
            require(
                re.fullmatch(
                    rf"tess\d{{13}}-s{s:04d}-{row['tic']:016d}-\d{{4}}-s_lc\.fits", name
                ),
                "product identity",
            )
    return data


def forecast(visit, row):
    events = tr.measurements(visit, row)
    if len(events) < 2:
        return None
    t = np.array(events)[:, 0]
    p = row["period"]
    n = np.rint((t - t[0]) / p)
    if np.any(np.diff(n) < 1) or np.any(abs(t - t[0] - n * p) > p / 4):
        return None
    return dict(
        epoch=float(np.median(t - n * p)),
        period=p,
        last=float(visit[0][-1]),
        events=len(events),
    )


def contrast(visit, row, clock):
    t, f, _ = visit
    p = clock["period"]
    e = clock["epoch"]
    d = row["hours"] / 24
    k = row["phase_count"]
    # Sample the closest data point within one half cadence. Distinct
    # offsets cannot use the same sample. Phase windows do not overlap.
    cadence = 2 / tr.DAY
    h = int(np.floor(0.25 * d / cadence))
    offsets = np.arange(-h, h + 1) * cadence
    shifts = (
        p * np.arange(k)[:, None, None] / k
        + d * np.array([-1, 0, 1])[None, :, None]
        + offsets
    )
    rows = []
    for n in range(int(np.floor((t[0] - e) / p)), int(np.ceil((t[-1] - e) / p)) + 1):
        grid = e + n * p + shifts
        right = np.clip(np.searchsorted(t, grid), 1, len(t) - 1)
        loc = np.where(
            abs(t[right] - grid) < abs(t[right - 1] - grid), right, right - 1
        )
        ok = np.all(abs(t[loc] - grid) < cadence / 2, axis=(0, 1))
        if ok.sum() < max(5, 0.7 * len(ok)):
            continue
        med = np.median(f[loc[:, :, ok]], axis=-1)
        rows.append((0.5 * (med[:, 0] + med[:, 2]) - med[:, 1]) * 1e6)
    return dict(
        pairs=len(rows),
        scores=np.median(rows, axis=0).tolist() if len(rows) >= 2 else [],
    )


def observe(visit, row, clock):
    require(visit[0][0] > clock["last"] + 240, "overlapping visits")
    primary = contrast(visit, row, clock)
    try:
        events = tr.measurements(visit, row)
        deltas = [
            abs(tr.distance(clock, t, clock["epoch"], row["period"])[1])
            for t, _ in events
        ]
        timing = dict(
            events=len(events),
            median_minutes=float(np.median(deltas)) if len(events) >= 2 else None,
        )
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as ex:
        timing = dict(error=type(ex).__name__)
    return dict(
        **primary,
        timing=timing,
        status="scored" if primary["scores"] else "insufficient common coverage",
    )


def process(folder, row, early=None):
    j = int(early is not None)
    s, name = row["sectors"][j], row["products"][j]
    rec = dict(tic=row["tic"], phase_count=row["phase_count"], product=name)
    if j:
        rec.update(scores=[], pairs=0)
        if not early.get("clock"):
            return dict(rec, status="early: " + early["status"])
    try:
        digest = retrieve((folder, (s, f"{row['tic']:016d}", name)))
        if not digest:
            return dict(rec, status="unavailable")
        rec["sha256"] = digest
        path = folder / "fits" / name
        require(tr.digest(path) == digest, "changed input")
        visit = tr.native_flux(path, s, row["tic"])
        if visit is None:
            return dict(rec, status="insufficient data")
        if not j:
            clock = forecast(visit, row)
            return dict(
                rec, clock=clock, status="frozen" if clock else "no early clock"
            )
        return dict(rec, **observe(visit, row, early["clock"]))
    except (ValueError, OSError, ArithmeticError, np.linalg.LinAlgError) as ex:
        return dict(rec, status="invalid input or reduction", error=type(ex).__name__)


def summary(rows):
    timed = [
        r["timing"]["median_minutes"]
        for r in rows
        if r.get("timing", {}).get("median_minutes") is not None
    ]
    scored = [r["scores"] for r in rows if r["scores"]]
    return dict(
        hosts=len(rows),
        status=dict(Counter(r["status"] for r in rows)),
        scored=len(scored),
        recovered=sum(x[0] > max(0, *x[1:]) for x in scored),
        timed=len(timed),
        median_minutes=float(np.median(timed)) if timed else None,
        promoted=False,
    )


def lockrows(doc, data, j):
    for row, rec in zip(data, doc["rows"], strict=True):
        require(
            (row["tic"], row["products"][j], row["phase_count"])
            == (rec["tic"], rec["product"], rec["phase_count"]),
            "host or sector changed",
        )
        if j:
            require((rec["status"] == "scored") == bool(rec["scores"]), "score status")
            if rec["scores"]:
                require(
                    len(rec["scores"]) == rec["phase_count"]
                    and rec["pairs"] >= 2
                    and np.isfinite(rec["scores"]).all(),
                    "score vector",
                )


def recount():
    data = targets()
    frozen = load(HERE / "forecasts.json")
    results = load(HERE / "results.json")
    require(
        frozen["protocol"]["roster"] == tr.digest(HERE / "roster.json")
        and results["forecast"] == tr.digest(HERE / "forecasts.json")
        and identity(frozen["protocol"])
        == (HERE / "reservation.sha256").read_text().strip()
        and all(
            tr.digest(BASE / k) == v for k, v in frozen["protocol"]["software"].items()
        ),
        "broken chain",
    )
    for j, doc in enumerate((frozen, results)):
        lockrows(doc, data, j)
    require(summary(results["rows"]) == results["summary"], "score mismatch")
    print(json.dumps(results["summary"], indent=2))


def run(action, folder, seal):
    folder = folder.resolve()
    require(
        not folder.is_relative_to(BASE.parent), "use private folder outside checkout"
    )
    data = targets()
    files = folder / "fits"
    files.mkdir(parents=True, exist_ok=True)
    policy = protocol()
    require(not (HERE / "results.json").exists(), "retired cohort")
    require(
        identity(policy) == (HERE / "reservation.sha256").read_text().strip(),
        "software or selection changed",
    )
    if action == "forecast":
        require(seal == identity(policy), "wrong protocol seal")
        require(not any(files.iterdir()), "previous archive access")
        write(folder / "enrolled.json", policy)
        early = [None] * len(data)
    else:
        path = folder / "forecasts.json"
        require(
            seal == tr.digest(path) == tr.digest(HERE / "forecasts.json"),
            "wrong forecast seal",
        )
        doc = load(path)
        require(
            doc["protocol"] == policy == load(folder / "enrolled.json"),
            "changed protocol",
        )
        lockrows(doc, data, 0)
        early = doc["rows"]
        for rec in early:
            if rec.get("sha256"):
                require(
                    tr.digest(files / rec["product"]) == rec["sha256"],
                    "changed early visit",
                )
        require(
            not any((files / r["products"][1]).exists() for r in data),
            "test visit already present",
        )
        # Exclusive creation claims the reveal before the first request.
        # A crash after this point retires the batch rather than trying again.
        write(folder / "consumed.json", dict(forecast=seal))
    with ThreadPoolExecutor(3) as pool:
        rows = list(pool.map(lambda row, old: process(folder, row, old), data, early))
    require(policy == protocol(), "changed during acquisition")
    if action == "forecast":
        dest = folder / "forecasts.json"
        write(dest, dict(protocol=policy, rows=rows))
    else:
        dest = folder / "results.json"
        write(dest, dict(forecast=seal, rows=rows, summary=summary(rows)))
    print(dest.name, tr.digest(dest), Counter(r["status"] for r in rows))


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["seal", "forecast", "reveal", "recount"])
    parser.add_argument("args", nargs="*")
    args = parser.parse_args()
    if args.action == "seal":
        print(identity(protocol()))
    elif args.action == "recount":
        recount()
    else:
        folder, seal = args.args
        run(args.action, Path(folder), seal)
