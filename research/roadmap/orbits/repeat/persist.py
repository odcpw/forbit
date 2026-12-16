"""Same 179 hosts, same clocks, second listed later visit. No later fits of a clock."""

import argparse
import gzip
import json
import re
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from score import vote

# isort: split
from observe import (
    D,
    digest,
    past,
    protocol,
    read,
    require,
    retrieve,
    sha,
    trials,
    write,
)


def choose(first, prior):
    pool = read(prior / "pool.json")
    require(
        sha((prior / "pool.json").read_bytes()) == read(prior / "roster.json")["pool"]
        and sha((prior / "roster.json").read_bytes())
        == read(HERE.parents[2] / "round-eleven/timing/seal.json")["roster"],
        "list provenance",
    )
    starts = {r[1]: r[0] for r in first if r}
    root = prior.parents[1]
    found = {}
    for s in sorted(int(n) for n in pool["inputs"] if n.isdigit()):
        names = [
            root / f"reserve8/transfer/lists/{s}.txt",
            root / f"reserve9/blind/lists/{s}.txt",
            root / f"reserve9/multi/lists/{s}.txt.gz",
        ]
        p = next(path for path in names if path.exists())
        raw = gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes()
        require(sha(raw) == pool["inputs"][str(s)], "changed product list")
        for name, k in re.findall(
            rf"^curl -C - -L -o (tess\d{{13}}-s{s:04d}-(\d{{16}})-\d{{4}}-s_lc\.fits) ",
            raw.decode(),
            re.MULTILINE,
        ):
            if k in starts and s > starts[k]:
                found.setdefault(k, [s, k, name])
    later = [found.get(r[1]) if r else None for r in first]
    keep = {a[2] for a in later if a}
    require(
        not any(p.name in keep for p in root.glob("reserve*/**/*_lc.fits")),
        "earlier exposure",
    )
    return later


def independent(visit, trial):
    t, y = visit
    period, epoch, width = trial
    result = {}
    for i in np.unique(np.rint((t - epoch) / period).astype(int)):
        center = epoch + i * period
        if center < t[0] or center > t[-1]:
            continue
        phase = t - center
        use = np.abs(phase) <= min(2 * width, 0.49 * period)
        x = phase[use]
        frac = (
            np.maximum(
                0, np.minimum(x + D / 2, width / 2) - np.maximum(x - D / 2, -width / 2)
            )
            / D
        )
        if sum(frac * frac) < 1.5:
            continue
        side = frac == 0
        if min(sum(x[side] < 0), sum(x[side] > 0)) < 2:
            continue
        design = np.column_stack([np.ones(len(x)), x])
        line = np.linalg.lstsq(design[side], y[use][side], rcond=None)[0]
        value = np.linalg.lstsq(frac[:, None], design @ line - y[use], rcond=None)[0][0]
        result[i] = round(float(value) * 1e9)
    return [
        d - result[i + 1] for i, d in result.items() if i % 2 == 0 and i + 1 in result
    ]


def evaluate(root, plan, early):
    hashes = read(root / "later.json")
    rows = []
    for r, p, h in zip(early, plan, hashes, strict=True):
        group, s, clock, last, trained = r
        out = {
            "group": group,
            "sector": p[0] if p else None,
            "gap": p[0] - s - 2 if p else None,
            "training": sorted(trained),
            "scores": {},
        }
        visit = past.exposure(root / "fits" / p[2], *p[:2], h) if p and h else None
        out["state"] = (
            "unlisted"
            if not p
            else "unavailable"
            if not h
            else "sampling"
            if visit is None
            else "observed"
        )
        if visit is not None:
            require(visit[0][0] > last, "overlapping windows")
            for name, trial in trials(*clock).items():
                if name not in trained:
                    continue
                ds = independent(visit, trial)
                a, stable = trained[name]
                for title, z in [(name, a)] + (
                    [("reverse", -a)] if name == "primary" else []
                ):
                    out["scores"][title] = [
                        stable,
                        abs(z),
                        [2 * abs(d) - abs(2 * d - z) for d in ds],
                    ]
        rows.append(out)
    return {"products": digest(hashes), "rows": rows}


def sealed(plan):
    return {
        "plan": digest(plan),
        "listed": sum(bool(p) for p in plan),
        "code": {
            p: sha((HERE / p).read_bytes())
            for p in (
                "persist.py",
                "Persistence.md",
                "lock.json",
                "votes.json",
                "catalogue.json",
            )
        },
    }


def run(root, prior, fetch):
    nxt = root / "next"
    first = read(root / "plan.json")
    early = read(root / "early.json")
    lock = read(HERE / "lock.json")
    require(
        protocol() == lock["code"]
        and digest(early) == lock["early"]
        and digest(first) == lock["plan"],
        "frozen inputs",
    )
    if prior:
        nxt.mkdir(exist_ok=True)
        require(not (nxt / "fits").exists(), "already acquired")
        plan = choose(first, prior)
        write(nxt / "plan.json", plan)
        return sealed(plan)
    plan = read(nxt / "plan.json")
    require(sealed(plan) == read(HERE / "next.json"), "changed seal")
    require(
        all(
            a and b[0] > a[0] and a[1] == b[1]
            for a, b in zip(first, plan, strict=True)
            if b
        ),
        "nonconsecutive selection",
    )
    before = evaluate(root, first, early)
    original = read(HERE / "votes.json")
    require(all(original[k] == v for k, v in before.items()), "independent first visit")
    if fetch:
        require(not (nxt / "later.json").exists(), "already acquired")
        (nxt / "fits").mkdir(exist_ok=True)
        with ThreadPoolExecutor(max_workers=3) as pool:
            hashes = list(pool.map(lambda p: retrieve((nxt, p)) if p else None, plan))
        write(nxt / "later.json", hashes)
    return evaluate(nxt, plan, early)


def classify(r, k):
    x = vote(r, k)
    return (
        "missing"
        if x is None
        else {0: "undecided", 1: "positive", -1: "negative"}[x[1]]
    )


def recount():
    one = read(HERE / "votes.json")["rows"]
    two = read(HERE / "follow.json")["rows"]
    labels = read(HERE / "catalogue.json")
    joined = list(zip(one, two, labels, strict=True))
    require(
        len(one) == 179
        and sum(bool(x["sector"]) for x in two) == read(HERE / "next.json")["listed"],
        "roster",
    )
    for a, b, _ in joined:
        require(
            a["group"] == b["group"] and a["training"] == b["training"],
            "different host",
        )
        require(not b["sector"] or b["sector"] > a["sector"], "different order")
    selected = [(b, k) for a, b, k in joined if classify(a, "primary") == "positive"]
    out = {
        "states": Counter(b["state"] for b in two),
        "new": Counter(classify(b, "primary") for b in two),
        "previous_positive": Counter(classify(b, "primary") for b, k in selected),
        "repeated": Counter(
            (b["group"] + "/" + k)
            for b, k in selected
            if classify(b, "primary") == "positive"
        ),
    }
    for rival in ("shift", "reverse"):
        votes = []
        for a, b, _ in joined:
            pair = [(classify(a, k), classify(b, k)) for k in ("primary", rival)]
            if any("missing" in v for v in pair):
                continue
            votes.append(
                (
                    (a["sector"], b["sector"]),
                    *[v == ("positive", "positive") for v in pair],
                )
            )
        sectors = {s for ss, _, _ in votes for s in ss}
        out[rival] = {
            "eligible": len(votes),
            "primary": sum(x for _, x, y in votes),
            "control": sum(y for _, x, y in votes),
            "both": sum(x and y for _, x, y in votes),
            "worst_omission": min(
                (sum(x - y for ss, x, y in votes if s not in ss) for s in sectors),
                default=0,
            ),
        }
    out["stop"] = any(
        out[k]["primary"] <= out[k]["control"] or out[k]["worst_omission"] <= 0
        for k in ("shift", "reverse")
    )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path, nargs="?")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--freeze", type=Path)
    g.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    obj = (
        run(
            args.work.resolve(),
            args.freeze.resolve() if args.freeze else None,
            args.fetch,
        )
        if args.work
        else recount()
    )
    print(json.dumps(obj, sort_keys=True, allow_nan=False, indent=2))
