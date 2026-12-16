"""Fixed secondary prediction on later S05 visits. No phase or period optimization."""

import argparse
import gzip
import re
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from fourth import load, native, prior, require, sha, write


def report(path, r):
    doc = path.read_bytes()
    require(b"<!DOCTYPE" not in doc and b"<!ENTITY" not in doc, "invalid XML")
    dv = ET.fromstring(doc)
    require(
        dv.tag.split("}")[-1] == "dvTargetResults"
        and dv.get("simData") == "false"
        and int(dv.get("ticId")) == r["tic"],
        "invalid result",
    )
    return dv.findall("{*}planetResults")


def schedule(root, index):
    [r] = [r for r in load(root / "targets.json") if r["code"] == "S05"]
    [dv] = (root / "dv").glob(f"*-s0001-s0065-{r['tic']:016d}-*_dvr.xml")
    first = report(dv, r)[0]
    require(first.get("planetNumber") == "1", "wrong signal")
    fit = first.find("{*}allTransitsFit")
    params = {x.get("name"): float(x.get("value")) for x in fit.iter() if x.get("name")}
    clock = [
        params["orbitalPeriodDays"],
        params["transitEpochBtjd"],
        params["transitDurationHours"] / 24,
    ]
    tasks = []
    for s in range(87, 97):
        path = index / f"{s}.txt.gz"
        if not path.exists():
            continue
        k = f"{r['tic']:016d}"
        src = gzip.decompress(path.read_bytes()).decode()
        hits = re.findall(
            rf"-o (tess[0-9]{{13}}-s{s:04d}-{k}-[0-9]{{4}}-s_lc\.fits) ", src
        )
        if hits:
            [name] = hits
            tasks.append([s, k, name])
    require(
        [a[0] for a in tasks] == [87, 88, 89, 90, 93, 94, 95, 96], "incomplete index"
    )
    return {"clock": clock, "tasks": tasks, "dv": sha(dv.read_bytes())}


def commitment(plan):
    return {
        "prediction": prior.digest(plan),
        "code": {
            f: sha((HERE / f).read_bytes())
            for f in ["Secondary.md", "secondary.py", "fourth.py", "collect.py"]
        },
    }


def depths(t, y, clock):
    p, h, w = clock
    row = {}
    for label, phase in zip(
        ["primary", "first", "secondary", "last"], [0, 0.25, 0.5, 0.75], strict=True
    ):
        n = np.rint((t - h) / p - phase)
        x = (t - h - (n + phase) * p) / w
        events = []
        for cycle in np.unique(n):
            local = n == cycle
            segments = [
                y[local & m]
                for m in (
                    abs(x) < 0.32,
                    (x > -1.50) & (x < -0.75),
                    (x > 0.75) & (x < 1.50),
                )
            ]
            if min(map(len, segments)) >= 14:
                a, b, c = map(np.median, segments)
                events.append(float((b + c) / 2 - a))
        row[label] = [
            len(events),
            round(float(np.median(events)), 1) if len(events) >= 5 else None,
        ]
    return row


def summarize(rows):
    eligible = [
        r for r in rows if r is not None and all(v[1] is not None for v in r.values())
    ]
    paired = [r["secondary"][1] - (r["first"][1] + r["last"][1]) / 2 for r in eligible]
    return {
        "complete": len(eligible),
        "positive": sum(d > 0 for d in paired),
        "above_both": sum(
            r["secondary"][1] > max(r["first"][1], r["last"][1]) for r in eligible
        ),
        "median_corrected_ppm": round(float(np.median(paired)), 1) if paired else None,
        "median_ppm": {
            k: round(float(np.median([r[k][1] for r in eligible])), 1)
            for k in eligible[0]
        }
        if eligible
        else {},
    }


def run(root, mode, index):
    folder = root / "secondary"
    require(not root.resolve().is_relative_to(HERE.parents[2]), "private directory")
    folder.mkdir(exist_ok=True)
    if mode == "seal":
        plan = schedule(root, index)
        require(not (folder / "fits").exists(), "already collected")
        write(folder / "plan.json", plan)
        write(HERE / "secondary-seal.json", commitment(plan))
        return
    plan = load(folder / "plan.json")
    require(commitment(plan) == load(HERE / "secondary-seal.json"), "changed schedule")
    (folder / "fits").mkdir(exist_ok=True)
    rows, receipts = [], {}
    for task in plan["tasks"]:
        s, k, name = task
        if mode == "fetch":
            prior.retrieve((folder, task))
        path = folder / "fits" / name
        if not path.exists():
            rows.append(None)
            continue
        t, y, receipts[name] = native(path, s, k)
        rows.append(depths(t, y, plan["clock"]))
    write(folder / "hashes.json", receipts)
    out = {
        "rows": rows,
        "summary": summarize(rows),
        "receipts": prior.digest(receipts),
        "production_eligible": False,
    }
    if mode == "fetch":
        write(HERE / "secondary.json", out)
    else:
        require(out == load(HERE / "secondary.json"), "changed follow-up")
    print(out["summary"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["seal", "fetch", "verify"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--index", type=Path)
    args = parser.parse_args()
    run(args.root, args.mode, args.index)
