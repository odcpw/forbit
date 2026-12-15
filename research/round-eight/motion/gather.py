"""Reserve disjoint three-night PS1 sequences for an extrapolation pilot."""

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

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "round-seven/motion"), str(ROOT / "round-five/motion")]
from astropy.time import Time
from collect import EPOCH, OLD, catalogue, direction, read, roster, save, sha
from collect_fields import choose, frame
from orbits import ARC, context, observer, tracks

N_FIELDS = 128
CAP = 1_860_000_000


def propose(base, earlier, root, fetch):
    previous = choose(base, earlier, False)
    previous = json.loads(json.dumps(previous))
    if previous != read(earlier / "selection.json"):
        raise ValueError("previous selection changed")
    history = read(base / "history.json")
    ztf = history["used"] + read(root / "recent.json")["used"]
    avoid = {(date.fromisoformat(p[2]) - EPOCH).days for p in ztf} | {55560}
    for block in read(base / "selection.json")["choices"]:
        avoid.update(int(x[0]) for night in block["epochs"] for x in night)
    for block in previous["choices"]:
        avoid.update(block["dates"])
    original = roster(history, (base / "seed").read_text())
    history["used"].extend(original)
    second = roster(history, (earlier / "seed").read_text())
    excluded = np.stack([direction(p[:2]) for p in ztf + OLD + original + second])
    secret = root / "seed"
    if fetch and not secret.exists():
        with secret.open("x") as f:
            f.write(secrets.token_hex(32))
    rng = np.random.default_rng(int(secret.read_text(), 16))
    ob = np.radians(23.4393)
    pole = np.array([0, -np.sin(ob), np.cos(ob)])
    points = []
    unit = []
    for _ in range(10000):
        p = [
            round(rng.uniform(0, 360), 6),
            round(
                np.degrees(np.arcsin(rng.uniform(*np.sin(np.radians([-20, 65]))))), 6
            ),
        ]
        vec = np.array(direction(p))
        if abs(pole @ vec) < np.sin(np.radians(12)):
            continue
        if np.any(excluded @ vec >= np.cos(np.radians(2))):
            continue
        if unit and np.any(np.array(unit) @ vec >= np.cos(np.radians(2))):
            continue
        points.append(p)
        unit.append(vec)
        if len(points) == N_FIELDS:
            return points, avoid
    raise ValueError("too few pointings")


def metadata(base, earlier, root, fetch):
    points, avoid = propose(base, earlier, root, fetch)
    with ThreadPoolExecutor(3) as pool:
        cats = list(pool.map(lambda p: catalogue(root, p, not fetch), points))
    if not all(cats):
        raise ValueError("missing catalogue, retry with same local cache")
    return points, avoid, cats


def pointing(center, rows):
    # Offset single-night cutouts to follow one fiducial circular trajectory.
    times = Time(
        [np.mean([r[0] for r in night]) for night in rows], format="mjd", scale="utc"
    )
    # Anchor the search cell at the training midpoint.
    ctx = context([times[0].tai.mjd, times[1].tai.mjd], center)
    days = (times.tdb - (times[0] + (times[1] - times[0]) / 2).tdb).jd
    ctx = ctx[0], days, ctx[2], observer(times)
    path = tracks(
        ctx, np.array([40]), np.zeros(1), np.zeros((1, 2)), np.ones(1), np.zeros(1)
    )[0]
    result = []
    for offset in path:
        x, y, z = ctx[0][0] + offset @ ctx[0][1:] / ARC
        pos = np.degrees(
            [np.arctan2(y, x) % (2 * np.pi), np.arctan2(z, np.hypot(x, y))]
        )
        result.append(np.round(pos, 7).tolist())
    return result


def select(base, earlier, root, fetch):
    points, avoid, cats = metadata(base, earlier, root, fetch)
    options = []
    for i, cat in enumerate(cats):
        nights = cat["nights"]
        for a, b, c in itertools.combinations(sorted(set(nights) - avoid), 3):
            if c - a > 16 or b - a > 9 or c - b > 9:
                continue
            rows = [nights[d] for d in (a, b, c)]
            priority = (
                c
                - a
                + 1.25 * (c - b) / (b - a)
                - 1.5 * sum(len(day) == 4 for day in rows)
            )
            options.append((priority, i, [a, b, c], rows))
    selected = []
    used = set()
    bound = 0
    side = 896
    cap = side**2 * 4 + 65536
    for _, i, dates, rows in sorted(options):
        if i in used or avoid.intersection(dates):
            continue
        extra = cap * sum(map(len, rows))
        if bound + extra > CAP:
            continue
        centers = pointing(points[i], rows)
        if any(
            np.dot(direction(p), direction(points[i])) < np.cos(np.radians(0.4))
            for p in centers
        ):
            continue
        selected.append(
            {
                "center": points[i],
                "dates": dates,
                "positions": centers,
                "rows": rows,
                "width": side,
                "cap": cap,
            }
        )
        bound += extra
        used.add(i)
        avoid.update(dates)
    return {
        "choices": selected,
        "prior": sha((earlier / "selection.json").read_bytes()),
        "recent": sha((root / "recent.json").read_bytes()),
        "catalogues": [c["sha256"] for c in cats],
        "proposed_sha256": sha(json.dumps(points).encode()),
        "byte_cap": bound,
    }


def collect(base, earlier, root, fetch=False):
    os.umask(0o077)
    if any(
        root.is_relative_to(x) or x.is_relative_to(root)
        for x in (base, earlier, ROOT.parent)
    ):
        raise ValueError("use distinct private folders")
    ledger = root / "receipts.json"
    if ledger.exists():
        fetch = False
    selected = root / "selection.json"
    spec = json.loads(json.dumps(select(base, earlier, root, fetch)))
    if fetch and not selected.exists():
        save(selected, spec)
    if read(selected) != spec:
        raise ValueError("selection changed")
    print(
        "Selected",
        len(spec["choices"]),
        "three-night fields. Max MiB",
        spec["byte_cap"] // 2**20,
        file=sys.stderr,
        flush=True,
    )

    def one(item):
        request, row = item
        try:
            return frame(root, request, row, fetch)
        except ValueError as exc:
            if str(exc) == "incomplete or oversized warp":
                return None
            raise

    results = []
    with ThreadPoolExecutor(3) as pool:
        for field in spec["choices"]:
            tasks = [
                ({**field, "center": p}, r)
                for p, rows in zip(field["positions"], field["rows"], strict=True)
                for r in rows
            ]
            results.append(list(pool.map(one, tasks)))
            print(
                "Attempted",
                len(results),
                "fields, images retrieved",
                sum(bool(x) for part in results for x in part),
                file=sys.stderr,
                flush=True,
            )
    hashes = [p["sha256"] for seq in results for p in seq if p]
    if len(hashes) != len(set(hashes)):
        raise ValueError("reused image")
    manifest = {"fields": results, "selection": sha(selected.read_bytes())}
    if fetch:
        save(ledger, manifest)
    if read(ledger) != manifest:
        raise ValueError("exposure records changed")
    return spec["choices"], results


def arguments(fetch=False):
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("base", "earlier", "root"):
        parser.add_argument("--" + k, required=True, type=lambda p: Path(p).resolve())
    if fetch:
        parser.add_argument("--fetch", action="store_true")
    return parser.parse_args()


if __name__ == "__main__":
    collect(**vars(arguments(True)))
