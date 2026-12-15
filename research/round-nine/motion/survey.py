"""Southern Pan-STARRS pointings for a mask-first development sample."""

import argparse
import itertools
import json
import os
import secrets
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parents[1]
sys.path.insert(0, str(RESEARCH / "round-eight/motion"))
from gather import (
    EPOCH,
    OLD,
    catalogue,
    direction,
    frame,
    pointing,
    propose,
    read,
    roster,
    save,
    sha,
)

PROPOSALS = 300


def exclusions(root, base, earlier, prior):
    """Run once on the archive host. Only the compact mask is needed for replay."""
    old, dates = propose(base, earlier, prior / "motion", False)
    last = read(prior / "motion/selection.json")
    if sha(json.dumps(old).encode()) != last["proposed_sha256"]:
        raise ValueError("inconsistent archive")
    dates.update(d for item in last["choices"] for d in item["dates"])
    history = read(base / "history.json")
    first = roster(history, (base / "seed").read_text())
    history["used"].extend(first)
    second = roster(history, (earlier / "seed").read_text())
    past = read(prior / "transfer/mask.json")
    stars = past["positions"]
    sites = past["fields"] + first + second + old + OLD
    current = read(root / "recent.json")["used"]
    dates.update((date.fromisoformat(d) - EPOCH).days for _, _, d in current)
    sites.extend(p[:2] for p in current)
    products = sorted((prior / "transfer/fits").glob("*.fits"))
    if (
        len(products) != 1316
        or sha((prior / "transfer/mask.json").read_bytes())
        != read(RESEARCH / "round-eight/transfer/lock.json")["admission"]["mask"]
    ):
        raise ValueError("inconsistent stellar exclusions")
    for path in products:
        h = fits.getheader(path)
        stars.append([h["RA_OBJ"], h["DEC_OBJ"]])
    history = read(root.parent / "history.json")
    for k in ("reserved", "current", "previous"):
        stars.extend(history[k])
    mask = {
        "targets": stars,
        "sites": sites,
        "dates": sorted(dates),
        "recent": sha((root / "recent.json").read_bytes()),
    }
    path = root / "exclusions.json"
    if not path.exists():
        save(path, mask)
    if read(path) != json.loads(json.dumps(mask)):
        raise ValueError("prior mask changed")


def positions(root, online):
    mask = read(root / "exclusions.json")
    if mask["recent"] != sha((root / "recent.json").read_bytes()):
        raise ValueError("stale mask")
    secret = root / "seed"
    if not secret.exists() and online:
        with secret.open("x") as f:
            f.write(secrets.token_hex(32))
    rng = np.random.default_rng(int(secret.read_text(), 16))
    stars = np.array([direction(p[:2]) for p in mask["targets"]])
    sites = np.array([direction(p[:2]) for p in mask["sites"]])
    ob = np.radians(23.4393)
    pole = np.array([0, -np.sin(ob), np.cos(ob)])
    proposals = []
    vectors = []
    for _ in range(20000):
        p = [
            round(rng.uniform(0, 360), 6),
            round(
                np.degrees(np.arcsin(rng.uniform(*np.sin(np.radians([-26, -5.5]))))), 6
            ),
        ]
        v = np.array(direction(p))
        if v @ pole > -np.sin(np.radians(12.5)):
            continue
        if np.any(stars @ v >= np.cos(np.radians(0.55))) or np.any(
            sites @ v >= np.cos(np.radians(2))
        ):
            continue
        if vectors and np.any(np.array(vectors) @ v >= np.cos(np.radians(1.5))):
            continue
        proposals.append(p)
        vectors.append(v)
        if len(proposals) == PROPOSALS:
            return proposals, set(mask["dates"])
    raise ValueError("insufficient independent fields")


def metadata(root, online):
    loc, avoid = positions(root, online)
    with ThreadPoolExecutor(3) as pool:
        cats = list(pool.map(lambda p: catalogue(root, p, not online), loc))
    if not all(cats):
        raise ValueError("incomplete metadata, retry same sample")
    return loc, avoid, cats


CAP = 960 * 2**20
SIDE = 1152


def sky_center(root, rows, online):
    from collect import BASE, fetch

    cells = {tuple(x[2].split("/")[2:4]) for n in rows for x in n}
    if len(cells) != 1:
        raise ValueError("inconsistent skycell")
    a, b = next(iter(cells))
    url = BASE + f"ps1filenames.py?skycell={int(a):04d}.{int(b):03d}"
    blob = fetch(
        root, url, "txt", lambda b: b.startswith(b"projcell subcell "), not online
    )
    if not blob:
        raise ValueError("missing skycell metadata")
    _, line, *_ = blob.decode().splitlines()
    i, j, x, y, *_ = line.split()
    if int(a) != int(i) or int(b) != int(j):
        raise ValueError("skycell mismatch")
    return [float(x), float(y)], sha(blob)


def center_positions(center, rows):
    # Minimize skycell edge loss by putting the endpoint midpoint at the skycell center.
    point = direction(center)
    current = center
    for _ in range(2):
        positions = pointing(current, rows)
        v = (
            np.array(direction(current))
            + point
            - 0.5 * (np.array(direction(positions[0])) + direction(positions[-1]))
        )
        a, d = np.degrees(
            [
                np.arctan2(v[1], v[0]) % (2 * np.pi),
                np.arctan2(v[2], np.hypot(v[0], v[1])),
            ]
        )
        current = [round(a, 7), round(d, 7)]
    return current, pointing(current, rows)


def select(root, online):
    points, avoid, cats = metadata(root, online)
    mask = read(root / "exclusions.json")
    stars = np.array([direction(p[:2]) for p in mask["targets"]])
    sites = np.array([direction(p[:2]) for p in mask["sites"]])
    pole = [0, -np.sin(np.radians(23.4393)), np.cos(np.radians(23.4393))]
    options = []
    for i, cat in enumerate(cats):
        nights = cat["nights"]
        for a, b, c in itertools.combinations(sorted(set(nights) - avoid), 3):
            if c - a > 16 or b - a > 9 or c - b > 14:
                continue
            rows = [nights[d] for d in [a, b, c]]
            rank = (
                c - a + 1.25 * (c - b) / (b - a) - 1.5 * sum(len(q) == 4 for q in rows)
            )
            options.append((i >= 180, rank, i, [a, b, c], rows))
    bound = 0
    selected = []
    taken = set()
    centers = []
    cap = SIDE**2 * 4 + 65536
    for _, _, i, dates, rows in sorted(options):
        if i in taken or avoid.intersection(dates):
            continue
        extra = cap * sum(map(len, rows))
        if bound + extra > CAP:
            continue
        target, receipt = sky_center(root, rows, online)
        center, positions = center_positions(target, rows)
        all_vec = np.array([direction(r) for r in [center, *positions]])
        if (
            np.any(all_vec @ pole >= -np.sin(np.radians(12)))
            or np.any(stars @ all_vec.T >= np.cos(np.radians(0.2)))
            or np.any(sites @ all_vec.T >= np.cos(np.radians(1.35)))
            or np.any(all_vec @ direction(target) < np.cos(np.radians(0.19)))
            or (
                centers
                and np.any(np.array(centers) @ all_vec.T >= np.cos(np.radians(0.65)))
            )
        ):
            continue
        selected.append(
            {
                "center": center,
                "dates": dates,
                "positions": positions,
                "rows": rows,
                "width": SIDE,
                "cap": cap,
                "skycell": receipt,
            }
        )
        taken.add(i)
        centers.extend(all_vec)
        avoid.update(dates)
        bound += extra
    return {
        "choices": selected,
        "avoid": sha((root / "exclusions.json").read_bytes()),
        "proposals": sha(json.dumps(points).encode()),
        "catalogues": [c["sha256"] for c in cats],
        "byte_cap": bound,
    }


def gather(root, online):
    if root.is_relative_to(RESEARCH.parent):
        raise ValueError("private storage required")
    receipts = root / "receipts.json"
    if receipts.exists():
        online = False
    plan = root / "selection.json"
    data = json.loads(json.dumps(select(root, online)))
    if online and not plan.exists():
        save(plan, data)
    if read(plan) != data:
        raise ValueError("changed selection")
    print(
        "fields",
        len(data["choices"]),
        "maximum MiB",
        data["byte_cap"] // 2**20,
        file=sys.stderr,
        flush=True,
    )

    def one(item):
        choice, row = item
        try:
            return frame(root, choice, row, online)
        except ValueError as exc:
            if str(exc) == "incomplete or oversized warp":
                return None
            raise

    # The pilot had four fields already in progress when the early exit
    # was introduced. Preserve their submitted requests on exact replay.
    started = (
        {0, 1, 2, 9}
        if sha(plan.read_bytes())
        == "d62300c6882b0e72284e393f06cc8ed93e2a5ac58a32c37e90643337b868c47e"
        else set()
    )
    from collections import Counter

    from reduction import choose

    results = [[] for _ in data["choices"]]
    stopped = set()
    saved = 0
    with ThreadPoolExecutor(5) as pool:
        for night in range(3):
            stages = []
            for i, field in enumerate(data["choices"]):
                rows = field["rows"][night]
                if i in stopped:
                    saved += len(rows)
                    results[i].extend([None] * len(rows))
                    continue
                spec = {
                    **field,
                    "center": field["positions"][night],
                    "dates": [field["dates"][night]],
                    "rows": rows,
                }
                stages.append(
                    (i, spec, [pool.submit(one, (spec, row)) for row in rows])
                )
            for i, spec, jobs in stages:
                returned = [job.result() for job in jobs]
                results[i].extend(returned)
                if (
                    i not in started
                    and night < 2
                    and not choose(root, spec, returned, Counter())
                ):
                    stopped.add(i)
                print(
                    "night",
                    night + 1,
                    "field",
                    i + 1,
                    "images",
                    sum(bool(x) for f in results for x in f),
                    "stopped",
                    len(stopped),
                    file=sys.stderr,
                    flush=True,
                )
    hashes = [x["sha256"] for f in results for x in f if x]
    if len(set(hashes)) != len(hashes):
        raise ValueError("duplicate image")
    doc = {
        "fields": results,
        "selection": sha(plan.read_bytes()),
        "saved": saved,
        "stopped": sorted(stopped),
    }
    if online:
        save(receipts, doc)
    if read(receipts) != doc:
        raise ValueError("changed exposures")
    return data["choices"], results


if __name__ == "__main__":
    os.umask(0o077)
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--freeze", nargs=3, type=Path)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    root = args.root.resolve()
    if root.is_relative_to(RESEARCH.parent):
        raise ValueError("private storage required")
    if args.freeze:
        exclusions(root, *args.freeze)
    gather(root, args.fetch)
