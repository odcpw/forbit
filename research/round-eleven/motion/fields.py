"""Collect new PS1 warp sequences with a frozen private history and no scoring."""

import argparse
import itertools
import json
import os
import secrets
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "round-ten/motion"))
import acquire as a

COUNT = 640
CAP = 2200 * 2**20


def exclusions(root, ten):
    old = ten / "motion"
    mask = a.read(old / "exclusions.json")
    prior, *_ = a.proposals(old, False)
    mask["sites"].extend(prior)
    for name in ("selection.json", "wide-selection.json"):
        spec = a.read(old / name)
        if spec["proposals"] != a.sha(json.dumps(prior).encode()) or spec[
            "avoid"
        ] != a.sha((old / "exclusions.json").read_bytes()):
            raise ValueError("inconsistent round ten")
        for f in spec["choices"]:
            mask["sites"].extend([f["center"], *f["positions"]])
            mask["dates"].extend(f["dates"])
    ztf = a.read(root / "recent.json")["used"]
    mask["sites"].extend(row[:2] for row in ztf)
    mask["dates"].extend((date.fromisoformat(row[2]) - a.EPOCH).days for row in ztf)
    mask["dates"] = sorted(set(mask["dates"]))
    mask["recent"] = a.sha((root / "recent.json").read_bytes())
    prev = a.read(ten / "blind/exclude.json")
    mask["sites"].extend(prev["fields"])
    mask["targets"].extend(prev["positions"])
    station = a.read(root.parent / "history.json")
    for key in ("previous", "current", "reserved"):
        mask["targets"].extend(station[key])
    files = sorted((ten / "blind/fits").glob("*.fits"))
    if len(files) != 2617:
        raise ValueError("missing southern targets")
    for file in files:
        h = fits.getheader(file)
        mask["targets"].append([h["RA_OBJ"], h["DEC_OBJ"]])
    path = root / "exclusions.json"
    if not path.exists():
        a.save(path, mask)
    if mask != a.read(path):
        raise ValueError("changed exclusions")


def propose(root, fetch):
    mask = a.read(root / "exclusions.json")
    if mask["recent"] != a.sha((root / "recent.json").read_bytes()):
        raise ValueError("changed ZTF history")
    key = root / "seed"
    if fetch and not key.exists():
        with key.open("x") as handle:
            handle.write(secrets.token_hex(32))
    rng = np.random.default_rng(int(key.read_text(), 16))
    stars, sites = a.tree(mask["targets"]), a.tree(mask["sites"])
    points, vectors = [], []
    for _ in range(50000):
        pos = [
            round(rng.uniform(0, 360), 6),
            round(np.degrees(np.arcsin(rng.uniform(*np.sin(np.radians([15, 65]))))), 6),
        ]
        v = np.array(a.direction(pos))
        if (
            v @ a.POLE < np.sin(np.radians(12.5))
            or a.near(stars, v, 0.5)
            or a.near(sites, v, 1.5)
        ):
            continue
        if vectors and np.max(np.array(vectors) @ v) >= np.cos(np.radians(1.2)):
            continue
        points.append(pos)
        vectors.append(v)
        if len(points) == COUNT:
            return points, stars, sites, set(mask["dates"])
    raise ValueError("insufficient fresh fields")


def metadata(root, fetch):
    points, stars, sites, avoid = propose(root, fetch)
    with ThreadPoolExecutor(5) as pool:
        cats = list(pool.map(lambda p: a.catalogue(root, p, not fetch), points))
    if not all(cats):
        raise ValueError("metadata incomplete, retry with same cache")
    return points, stars, sites, avoid, cats


def select(root, fetch):
    points, stars, sites, avoid, cats = metadata(root, fetch)
    options = []
    for i, cat in enumerate(cats):
        nights = cat["nights"]
        for u, v, w in itertools.combinations(sorted(set(nights) - avoid), 3):
            if w - u > 28 or v - u > 9 or w - v > 21:
                continue
            rows = [nights[t] for t in (u, v, w)]
            rank = (
                w
                - u
                + 1.25 * (w - v) / (v - u)
                - 2 * sum(len(row) == 4 for row in rows)
            )
            options.append((rank, i, [u, v, w], rows))
    groups, used, vectors = [], set(), []
    cap = a.SIDE**2 * 4 + 65536
    for _, i, dates, rows in sorted(options):
        if i in used or avoid.intersection(dates):
            continue
        target, receipt = a.sky_center(root, rows, fetch)
        alternatives = []
        for shift in (0, 0.09, -0.09):
            center, positions = a.center_positions([target[0], target[1] + shift], rows)
            vec = np.stack([a.direction(p) for p in [center, *positions]])
            if (
                np.min(vec @ a.POLE) < np.sin(np.radians(12))
                or a.near(stars, vec, 0.2)
                or a.near(sites, vec, 1.1)
                or np.min(vec @ a.direction(target)) < np.cos(np.radians(0.19))
                or (
                    vectors
                    and np.max(vec @ np.array(vectors).T) >= np.cos(np.radians(0.65))
                )
            ):
                continue
            alternatives.append(
                {
                    "center": center,
                    "positions": positions,
                    "dates": dates,
                    "rows": rows,
                    "width": a.SIDE,
                    "cap": cap,
                    "skycell": receipt,
                }
            )
        if not alternatives:
            continue
        groups.append(alternatives)
        used.add(i)
        for option in alternatives:
            vectors.extend(
                a.direction(p) for p in [option["center"], *option["positions"]]
            )
        avoid.update(dates)
    return json.loads(
        json.dumps(
            {
                "groups": groups,
                "catalogues": [c["sha256"] for c in cats],
                "proposals": a.sha(json.dumps(points).encode()),
                "exclusions": a.sha((root / "exclusions.json").read_bytes()),
            }
        )
    )


def get(root, sub, row, fetch):
    try:
        return a.frame(root, sub, row, fetch)
    except ValueError as err:
        if str(err) == "incomplete or oversized warp":
            return None
        raise


def gather(root, fetch=False):
    if root.is_relative_to(a.RESEARCH.parent):
        raise ValueError("use private storage")
    selected = root / "selection.json"
    receipts = root / "receipts.json"
    fetch = fetch and not receipts.exists()
    plan = select(root, fetch)
    if fetch and not selected.exists():
        a.save(selected, plan)
    if not plan["groups"] or a.read(selected) != plan:
        raise ValueError("missing or changed plan")
    print(
        "Planned",
        len(plan["groups"]),
        "independent fields",
        file=sys.stderr,
        flush=True,
    )
    fields, records, log = [], [], []
    budget = 0
    with ThreadPoolExecutor(5) as pool:
        # Use all primary pointings before trying each substitute declination.
        finished = set()
        for offset in range(3):
            todo = {}
            for i, group in enumerate(plan["groups"]):
                if i in finished or offset >= len(group):
                    continue
                field = group[offset]
                need = sum(map(len, field["rows"])) * field["cap"]
                if budget + need > CAP:
                    continue
                budget += need
                todo[i] = (field, [])
            for night in range(3):
                queue = {}
                for i, (field, recs) in todo.items():
                    rows = field["rows"][night]
                    sub = dict(
                        field,
                        center=field["positions"][night],
                        rows=rows,
                        dates=[field["dates"][night]],
                    )
                    queue[i] = (
                        sub,
                        [pool.submit(get, root, sub, row, fetch) for row in rows],
                    )
                for i, (sub, jobs) in queue.items():
                    field, recs = todo[i]
                    part = [j.result() for j in jobs]
                    recs.extend(part)
                    losses = Counter()
                    valid = a.choose(root, sub, part, losses) is not None
                    log.append([i, offset, night, part, dict(losses)])
                    if not valid:
                        del todo[i]
                    elif night == 2:
                        finished.add(i)
                        fields.append(field)
                        records.append(recs)
                print(
                    "Pass",
                    offset + 1,
                    "night",
                    night + 1,
                    "still eligible",
                    len(todo),
                    "complete",
                    len(fields),
                    file=sys.stderr,
                    flush=True,
                )
            if len(finished) >= 6:
                break
    hashes = [r["sha256"] for _, _, _, part, _ in log for r in part if r]
    if len(hashes) != len(set(hashes)):
        raise ValueError("duplicate exposures")
    if len({d for f in fields for d in f["dates"]}) != 3 * len(fields):
        raise ValueError("duplicate dates")
    manifest = {"selection": a.sha(selected.read_bytes()), "attempts": log}
    if fetch:
        a.save(receipts, manifest)
    if a.read(receipts) != manifest:
        raise ValueError("altered receipts")
    return fields, records, log


if __name__ == "__main__":
    os.umask(0o077)
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--history", type=Path)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    root = args.root.resolve()
    if root.is_relative_to(a.RESEARCH.parent):
        raise ValueError("use private storage")
    if args.history:
        exclusions(root, args.history)
    gather(root, args.fetch)
