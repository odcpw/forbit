"""Predict a later alternating-depth pattern without using any later brightness."""

import argparse
import gzip
import json
import math
import os
import re
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
TIMING = BASE / "round-eleven/timing"
sys.path.insert(0, str(TIMING))
import study as past
from clocks import search
from prepare import D
from visits import require, retrieve, sha, write


def digest(x):
    return past.digest(x)


def read(path):
    return json.loads(path.read_bytes())


def planned(prior):
    """Select from filenames alone, verifying the old roster, clocks and lists."""
    inputs = read(prior / "pool.json")["inputs"]
    rows = past.roster(prior)
    forecasts = read(prior / "predictions.json")
    seal = read(TIMING / "seal.json")
    require(past.seal(prior, rows, forecasts) == seal, "previous timing seal")
    starts = {key: s for (_, s, key, _), _, _ in rows}
    require(len(starts) == len(rows) == 179, "duplicate target")
    future = {}
    root = prior.parents[1]
    for name in sorted(map(int, (k for k in inputs if k.isdecimal()))):
        options = [
            root / f"reserve8/transfer/lists/{name}.txt",
            root / f"reserve9/blind/lists/{name}.txt",
            root / f"reserve9/multi/lists/{name}.txt.gz",
        ]
        path = next(p for p in options if p.exists())
        raw = path.read_bytes()
        if path.suffix == ".gz":
            raw = gzip.decompress(raw)
        require(sha(raw) == inputs[str(name)], "changed list")
        pattern = rf"^curl -C - -L -o (tess\d{{13}}-s{name:04d}-(\d{{16}})-\d{{4}}-s_lc\.fits) "
        for product, key in re.findall(pattern, raw.decode(), re.MULTILINE):
            if key in starts and name > starts[key] + 2 and key not in future:
                future[key] = [name, key, product]
    plans = [future.get(r[0][2]) for r in rows]
    return rows, forecasts, plans


def contrasts(visit, spacing, epoch, duration):
    """Integer units of 0.001 ppm. Each sample belongs to at most one window."""
    t, y = visit
    radius = min(2 * duration, 0.49 * spacing)
    fits = {}
    for j in range(
        math.ceil((t[0] - epoch) / spacing), math.floor((t[-1] - epoch) / spacing) + 1
    ):
        x = t - (epoch + j * spacing)
        take = abs(x) <= radius
        xx = x[take]
        yy = y[take]
        template = np.clip((duration + D) / 2 - abs(xx), 0, D) / D
        out = template == 0
        if min(sum(out & (xx < 0)), sum(out & (xx > 0))) < 2:
            continue
        energy = template @ template
        if energy < 1.5:
            continue
        off = xx[out] - np.mean(xx[out])
        slope = off @ yy[out] / (off @ off)
        line = yy[out].mean() + slope * (xx - xx[out].mean())
        fits[j] = round(float(template @ (line - yy) / energy) * 1e9)
    return [d - fits[i + 1] for i, d in fits.items() if i % 2 == 0 and i + 1 in fits]


def trials(p, h, w):
    return {"primary": (p, h, w), "shift": (p, h + p / 4, w), "skipped": (p / 2, h, w)}


def train(row, pred, folder):
    (group, sector, key, names), one, two = row
    visits = [
        past.exposure(folder / "fits" / names[i], sector + i, key, check)
        for i, check in enumerate((one, two))
    ]
    box = search(visits)
    require(np.allclose(box[:2], pred[0], rtol=0, atol=1e-8), "different box")
    p, h = pred[1]
    data = {}
    for name, trial in trials(p, h, box[2]).items():
        first, second = (contrasts(s, *trial) for s in visits)
        if first and second:
            data[name] = [
                round(2 * float(np.median(first + second))),
                bool(np.median(first) * np.median(second) > 0),
            ]
    return [group, sector, [p, h, box[2]], pred[3], data]


def protocol():
    sources = [HERE / f for f in ("Protocol.md", "observe.py", "score.py")] + [
        TIMING / "seal.json"
    ]
    return {str(p.relative_to(BASE)): sha(p.read_bytes()) for p in sources}


def freeze(prior, work):
    rows, preds, plan = planned(prior)
    require(not (work / "fits").exists(), "later products present")
    names = {x[-1] for x in plan if x}
    require(len(names) == sum(bool(x) for x in plan), "duplicate visit")
    for path in prior.parents[1].glob("reserve*/**/*_lc.fits"):
        require(path.name not in names, "already local")
    frozen = [train(row, pred, prior) for row, pred in zip(rows, preds, strict=True)]
    write(work / "early.json", frozen)
    write(work / "plan.json", plan)
    return {
        "early": digest(frozen),
        "plan": digest(plan),
        "code": protocol(),
        "eligible": len(names),
        "list_counts": dict(
            Counter(f[0] for f, x in zip(frozen, plan, strict=True) if x)
        ),
        "early_counts": dict(Counter(k for f in frozen for k in f[-1])),
    }


def obtain(work, fetch):
    commit = read(HERE / "lock.json")
    rows = read(work / "early.json")
    plan = read(work / "plan.json")
    require(
        protocol() == commit["code"]
        and digest(rows) == commit["early"]
        and digest(plan) == commit["plan"],
        "unsealed input",
    )
    if fetch:
        require(not (work / "later.json").exists(), "already acquired")
        (work / "fits").mkdir(exist_ok=True)
        with ThreadPoolExecutor(max_workers=3) as pool:
            hashes = list(pool.map(lambda p: retrieve((work, p)) if p else None, plan))
        write(work / "later.json", hashes)
    hashes = read(work / "later.json")
    records = []
    for row, p, key in zip(rows, plan, hashes, strict=True):
        group, sector, clock, last, trained = row
        out = {
            "group": group,
            "sector": p[0] if p else None,
            "gap": p[0] - sector - 2 if p else None,
            "training": sorted(trained),
            "scores": {},
        }
        if not p or not key:
            out["state"] = "unlisted" if not p else "unavailable"
        else:
            visit = past.exposure(work / "fits" / p[-1], p[0], p[1], key)
            if visit is None:
                out["state"] = "sampling"
            else:
                out["state"] = "observed"
                require(visit[0][0] > last and p[0] > sector + 2, "visit overlap")
                for name, trial in trials(*clock).items():
                    if name not in trained:
                        continue
                    vals = contrasts(visit, *trial)
                    a, stable = trained[name]
                    for k, z in [(name, a)] + (
                        [("reverse", -a)] if name == "primary" else []
                    ):
                        gains = [abs(2 * d) - abs(2 * d - z) for d in vals]
                        out["scores"][k] = [stable, abs(z), gains]
        records.append(out)
    return {
        "lock": sha((HERE / "lock.json").read_bytes()),
        "products": digest(hashes),
        "rows": records,
    }


if __name__ == "__main__":
    os.umask(0o077)
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--freeze", type=Path)
    group.add_argument("--fetch", action="store_true")
    args = cli.parse_args()
    path = args.work.resolve()
    require(BASE.parent not in path.parents, "use a private directory")
    payload = (
        freeze(args.freeze.resolve(), path) if args.freeze else obtain(path, args.fetch)
    )
    print(json.dumps(payload, sort_keys=True, indent=2, allow_nan=False))
