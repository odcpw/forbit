"""Fresh development sample in a southern ecliptic band between historical fields."""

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
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "round-nine/motion"))
from survey import (
    EPOCH,
    RESEARCH,
    catalogue,
    center_positions,
    direction,
    frame,
    positions,
    read,
    save,
    sha,
    sky_center,
)

# isort: split
from reduction import choose

SIDE = 896
CAP = 1120 * 2**20
OB = np.radians(23.4393)
POLE = np.array([0, -np.sin(OB), np.cos(OB)])
COUNT = 450


def freeze(root, nine):
    before = nine / "motion"
    prev, _ = positions(before, False)
    spec = read(before / "selection.json")
    if (
        sha(json.dumps(prev).encode()) != spec["proposals"]
        or sha((before / "exclusions.json").read_bytes()) != spec["avoid"]
    ):
        raise ValueError("old footprint altered")
    mask = read(before / "exclusions.json")
    mask["sites"].extend(prev)
    for item in spec["choices"]:
        mask["sites"].extend([item["center"], *item["positions"]])
        mask["dates"].extend(item["dates"])
    previous = read(root / "recent.json")["used"]
    mask["sites"].extend(p[:2] for p in previous)
    mask["dates"].extend((date.fromisoformat(p[2]) - EPOCH).days for p in previous)
    mask["dates"] = sorted(set(mask["dates"]))
    mask["recent"] = sha((root / "recent.json").read_bytes())
    history = read(root.parent / "history.json")
    for group in ("reserved", "current", "previous"):
        mask["targets"].extend(history[group])
    # The revisit sample uses previously excluded stars. Add all northern
    # backgrounds and the entire previous stellar mask explicitly.
    old = nine / "blind"
    mask["targets"].extend(read(old / "exclude.json")["positions"])
    heads = sorted((old / "fits").glob("*.fits"))
    if len(heads) != 3920:
        raise ValueError("incomplete northern snapshot")
    for file in heads:
        h = fits.getheader(file)
        mask["targets"].append([h["RA_OBJ"], h["DEC_OBJ"]])
    path = root / "exclusions.json"
    if not path.exists():
        save(path, mask)
    if read(path) != mask:
        raise ValueError("footprint altered")


def tree(points):
    a, d = np.radians(np.array(points)[:, :2]).T
    return cKDTree(
        np.column_stack([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])
    )


def near(points, x, deg):
    return np.min(points.query(x)[0]) <= 2 * np.sin(np.radians(deg / 2))


def inside(vec, pad):
    return -np.sin(np.radians(45 - pad)) < vec @ POLE < -np.sin(np.radians(15 + pad))


def proposals(root, online):
    mask = read(root / "exclusions.json")
    if mask["recent"] != sha((root / "recent.json").read_bytes()):
        raise ValueError("recent mask altered")
    seed = root / "seed"
    if online and not seed.exists():
        with seed.open("x") as f:
            f.write(secrets.token_hex(32))
    rng = np.random.default_rng(int(seed.read_text(), 16))
    stars, sites = tree(mask["targets"]), tree(mask["sites"])
    points = []
    vectors = []
    for _ in range(100000):
        pos = [
            round(rng.uniform(0, 360), 6),
            round(np.degrees(np.arcsin(rng.uniform(*np.sin(np.radians([-26, 7]))))), 6),
        ]
        v = np.array(direction(pos))
        if not inside(v, 0.5) or near(stars, v, 0.5) or near(sites, v, 1.5):
            continue
        if vectors and np.max(np.array(vectors) @ v) >= np.cos(np.radians(1.1)):
            continue
        points.append(pos)
        vectors.append(v)
        if len(points) == COUNT:
            return points, stars, sites, set(mask["dates"])
    raise ValueError("no more distinct fields")


def metadata(root, online):
    points, stars, sites, avoid = proposals(root, online)
    with ThreadPoolExecutor(5) as pool:
        cats = list(pool.map(lambda p: catalogue(root, p, not online), points))
    if not all(cats):
        raise ValueError("missing metadata, retry on the same cache")
    return points, stars, sites, avoid, cats


def select(root, online, wide):
    points, stars, sites, avoid, cats = metadata(root, online)
    original = read(root / "selection.json") if wide else {"choices": [], "byte_cap": 0}
    avoid.update(d for f in original["choices"] for d in f["dates"])
    span, early, late = (28, 12, 21) if wide else (16, 9, 14)
    options = []
    for i, cat in enumerate(cats):
        nights = cat["nights"]
        for a, b, c in itertools.combinations(sorted(set(nights) - avoid), 3):
            if c - a > span or b - a > early or c - b > late:
                continue
            rows = [nights[d] for d in (a, b, c)]
            rank = (
                c
                - a
                + 1.25 * (c - b) / (b - a)
                - 2 * sum(len(row) == 4 for row in rows)
            )
            options.append((rank, i, [a, b, c], rows))
    total = 0
    selected = []
    centers = [
        direction(p)
        for f in original["choices"]
        for p in [f["center"], *f["positions"]]
    ]
    used = set()
    cap = SIDE**2 * 4 + 65536
    for _, i, dates, rows in sorted(options):
        extra = cap * sum(map(len, rows))
        if (
            i in used
            or avoid.intersection(dates)
            or total + extra + original["byte_cap"] > CAP
        ):
            continue
        target, receipt = sky_center(root, rows, online)
        anchor, positions_ = center_positions(target, rows)
        vec = np.stack([direction(p) for p in [anchor, *positions_]])
        if (
            not all(inside(v, 0.05) for v in vec)
            or near(stars, vec, 0.2)
            or near(sites, vec, 1.1)
            or np.min(vec @ direction(target)) < np.cos(np.radians(0.19))
            or (
                centers
                and np.max(vec @ np.array(centers).T) >= np.cos(np.radians(0.65))
            )
        ):
            continue
        selected.append(
            {
                "center": anchor,
                "dates": dates,
                "positions": positions_,
                "rows": rows,
                "width": SIDE,
                "cap": cap,
                "skycell": receipt,
            }
        )
        centers.extend(vec)
        used.add(i)
        avoid.update(dates)
        total += extra
        if wide:
            break
    return {
        "choices": selected,
        "avoid": sha((root / "exclusions.json").read_bytes()),
        "proposals": sha(json.dumps(points).encode()),
        "catalogues": [c["sha256"] for c in cats],
        "byte_cap": total,
    }


def gather(root, online=False, wide=False):
    if root.is_relative_to(RESEARCH.parent):
        raise ValueError("use private storage")
    prefix = "wide-" if wide else ""
    ledger = root / (prefix + "receipts.json")
    if ledger.exists():
        online = False
    path = root / (prefix + "selection.json")
    spec = json.loads(json.dumps(select(root, online, wide)))
    if online and not path.exists():
        save(path, spec)
    if not spec["choices"] or spec != read(path):
        raise ValueError("missing or altered plan")
    print(
        "Selected",
        len(spec["choices"]),
        "fields, max MiB",
        spec["byte_cap"] // 2**20,
        file=sys.stderr,
        flush=True,
    )

    def get(field, row):
        try:
            return frame(root, field, row, online)
        except ValueError as e:
            if str(e) == "incomplete or oversized warp":
                return None
            raise

    records = [[] for _ in spec["choices"]]
    stopped = set()
    with ThreadPoolExecutor(3 if wide else 5) as pool:
        for night in range(3):
            queue = []
            for i, field in enumerate(spec["choices"]):
                rows = field["rows"][night]
                if i in stopped:
                    records[i].extend([None] * len(rows))
                    continue
                sub = dict(
                    field,
                    center=field["positions"][night],
                    dates=[field["dates"][night]],
                    rows=rows,
                )
                queue.append((i, sub, [pool.submit(get, sub, row) for row in rows]))
            for i, sub, jobs in queue:
                group = [job.result() for job in jobs]
                records[i].extend(group)
                if not choose(root, sub, group, Counter()):
                    stopped.add(i)
                print(
                    "night",
                    night + 1,
                    "field",
                    i + 1,
                    "unusable",
                    len(stopped),
                    file=sys.stderr,
                    flush=True,
                )
    hashes = [r["sha256"] for field in records for r in field if r]
    if len(hashes) != len(set(hashes)):
        raise ValueError("reused image")
    doc = {
        "fields": records,
        "selection": sha(path.read_bytes()),
        "stopped": sorted(stopped),
    }
    if online:
        save(ledger, doc)
    if read(ledger) != doc:
        raise ValueError("archive altered")
    return spec["choices"], records


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--freeze", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--wide", action="store_true")
    args = p.parse_args()
    root = args.root.resolve()
    os.umask(0o077)
    if root.is_relative_to(RESEARCH.parent):
        raise ValueError("use private storage")
    if args.freeze:
        freeze(root, args.freeze)
    gather(root, args.fetch, args.wide)
