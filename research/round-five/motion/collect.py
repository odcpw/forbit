"""Private Pan-STARRS1 warp reserve. Metadata and finite-mask geometry only."""

import argparse
import hashlib
import itertools
import json
import math
import os
import random
import re
import secrets
import time
import warnings
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import numpy as np
from astropy import units
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning

BASE = "https://ps1images.stsci.edu/cgi-bin/"
SIZE = 640
TARGET = 16
CANDIDATES = 64
EPOCH = date(1858, 11, 17)
RULE = "ps1-geometry-v1"
# Earlier public motion fields and the separate archive format probe.
OLD = [
    (171.26, 4.04),
    (48.5, 18),
    (119, 20.8),
    (194, -5.97),
    (227, -17.5),
    (2.5, 1),
    (81, 24),
]


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def save(path, value):
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(value, sort_keys=True, allow_nan=False, indent=1))
    tmp.replace(path)


def direction(pair):
    a, d = np.radians(pair)
    return [np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)]


def roster(history, seed):
    old = np.array(
        [direction(p[:2]) for p in history["used"]] + [direction(p) for p in OLD]
    )
    rng = random.Random(seed)
    locations, selected = [], []
    for _ in range(100000):
        location = [
            round(rng.uniform(0, 360), 6),
            round(
                math.degrees(
                    math.asin(
                        rng.uniform(
                            math.sin(math.radians(-20)), math.sin(math.radians(65))
                        )
                    )
                ),
                6,
            ),
        ]
        vec = direction(location)
        if np.any(old @ vec >= math.cos(math.radians(11))):
            continue
        if selected and np.any(np.array(selected) @ vec >= math.cos(math.radians(6))):
            continue
        locations.append(location)
        selected.append(vec)
        if len(locations) == CANDIDATES:
            return locations
    raise ValueError("insufficient independent positions")


def fetch(root, url, kind, check, offline=False):
    path = root / (sha(url.encode()) + "." + kind)
    if path.exists():
        data = path.read_bytes()
        if not check(data):
            raise ValueError("invalid cached product")
        return data
    if offline:
        return None
    limit = 2_000_000 if kind == "fits" else 500_000
    for attempt in range(2):
        time.sleep(0.6 + attempt * 3)
        try:
            with urlopen(
                Request(url, headers={"User-Agent": "fOrbit PS1 research 0.5"}),
                timeout=22,
            ) as reply:
                data = reply.read(limit + 1)
            if len(data) <= limit and check(data):
                temp = path.with_suffix(".part")
                temp.write_bytes(data)
                temp.replace(path)
                return data
        except OSError as err:
            if getattr(err, "code", None) in (403, 404, 429, 503):
                break
    return None


def catalogue(root, pos, offline):
    url = (
        BASE
        + "ps1filenames.py?"
        + urlencode({"ra": pos[0], "dec": pos[1], "type": "warp"})
    )
    raw = fetch(root, url, "txt", lambda b: b.startswith(b"projcell subcell "), offline)
    if not raw:
        return None
    grouped = defaultdict(list)
    lines = raw.decode("ascii").splitlines()
    keys = lines[0].split()
    for line in lines[1:]:
        row = dict(zip(keys, line.split(), strict=True))
        if row["type"] != "warp" or row["badflag"] != "0":
            continue
        t = float(row["mjd"])
        if not (
            55000 <= t < 58000
            and row["filter"] in "grizy"
            and re.fullmatch(
                r"/rings\.v3\.skycell/[0-9]+/[0-9]+/rings\.v3\.skycell\.[0-9]+\.[0-9]+\.wrp\.[grizy]\.[0-9_]+\.fits",
                row["filename"],
            )
        ):
            continue
        grouped[int(t)].append((t, row["filter"], row["filename"]))
    nights = {}
    for day, frames in grouped.items():
        seq = []
        for f in sorted(frames):
            if not seq or (f[0] - seq[-1][0]) * 1440 >= 8:
                seq.append(f)
        if len(seq) >= 3 and 0.51 <= (seq[-1][0] - seq[0][0]) * 24 <= 5:
            if len(seq) > 4:
                seq = [seq[x] for x in np.linspace(0, len(seq) - 1, 4, dtype=int)]
            nights[day] = seq
    return {"sha256": sha(raw), "url": url, "nights": nights}


def plan(root, offline):
    history = read(root / "history.json")
    key = root / "seed"
    if not key.exists():
        if offline:
            raise ValueError("missing seed")
        key.write_text(secrets.token_hex(32))
    points = roster(history, key.read_text())
    with ThreadPoolExecutor(2) as pool:
        cats = list(pool.map(lambda p: catalogue(root, p, offline), points))
    return history, points, cats


def choose(history, points, cats):
    dates = {(date.fromisoformat(day) - EPOCH).days for _, _, day in history["used"]}
    dates.add(55560)  # instrument format check, never a reserve night
    chosen = []
    for i, (position, cat) in enumerate(zip(points, cats, strict=True)):
        if not cat:
            continue
        nights = cat["nights"]
        pairs = [
            (b - a, a, b)
            for a, b in itertools.combinations(sorted(nights), 2)
            if b - a <= 7 and not dates.intersection((a, b))
        ]
        if pairs:
            _, a, b = min(pairs)
            dates.update((a, b))
            chosen.append(
                {
                    "index": i,
                    "center": position,
                    "catalog": cat["sha256"],
                    "epochs": [nights[a], nights[b]],
                }
            )
        if len(chosen) == 32:
            break
    return chosen


def geometry(data, position, expected):
    """Map common angular locations through each WCS. No intensity statistics."""
    from io import BytesIO

    from scipy.ndimage import distance_transform_edt

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        with fits.open(BytesIO(data), memmap=False) as product:
            product.verify("exception")
            h = product[0].header
            image = product[0].data
            if (
                h["FPA.TELESCOPE"] != "PS1"
                or h["TIMESYS"] != "TAI"
                or h["FPA.FILTER"].split(".")[0] != expected[1]
                or image.shape != (SIZE, SIZE)
                or not 0 < h["EXPTIME"] < 300
            ):
                raise ValueError("instrument")
            start = Time(h["MJD-OBS"], format="mjd", scale="tai")
            mid = (start + float(h["EXPTIME"]) / 172800.0 * units.day).utc.mjd
            if (
                int(mid) != int(expected[0])
                or abs(start.utc.mjd - expected[0]) * 86400 > 5
            ):
                raise ValueError("timestamp")
            w = WCS(h)
            x, y = w.world_to_pixel_values(*position)
            if not w.has_celestial or not np.hypot(x - SIZE / 2, y - SIZE / 2) < 3:
                raise ValueError("pointing")
            if not np.allclose(
                [s.value * 3600 for s in w.proj_plane_pixel_scales()], 0.25, atol=0.001
            ):
                raise ValueError("scale")
            dy, dx = np.mgrid[-64:65, -64:65]
            u, v = w.world_to_pixel_values(
                position[0] + dx / 3600 / np.cos(np.radians(position[1])),
                position[1] + dy / 3600,
            )
            if not np.all(np.isfinite(u + v)) or not (
                np.minimum(u, v).min() > 0 and np.maximum(u, v).max() < SIZE - 1
            ):
                raise ValueError("footprint")
            finite = np.isfinite(image)
            if finite.mean() < 0.40:
                raise ValueError("masked")
            safe = distance_transform_edt(np.pad(finite, 1))[1:-1, 1:-1] >= 18
            return float(mid), safe[np.rint(v).astype(int), np.rint(u).astype(int)]


def frame(root, position, item, offline):
    url = (
        BASE
        + "fitscut.cgi?"
        + urlencode(
            {
                "ra": position[0],
                "dec": position[1],
                "size": SIZE,
                "format": "fits",
                "red": item[2],
            },
            safe="/",
        )
    )
    data = fetch(
        root,
        url,
        "fits",
        lambda b: b.startswith(b"SIMPLE  ") and len(b) % 2880 == 0,
        offline,
    )
    row = {"url": url, "estimated_mjd": item[0], "band": item[1]}
    if data is None:
        return dict(row, status="unavailable"), None
    row.update(sha256=sha(data), bytes=len(data))
    try:
        mid, mask = geometry(data, position, item)
    except (KeyError, ValueError, OSError, TypeError) as err:
        return dict(row, status="excluded", reason=str(err)[:64]), None
    return dict(row, status="usable", mjd_utc=mid), mask


def block(root, spec, pool, offline):
    epochs = spec["epochs"]
    results = list(
        pool.map(
            lambda t: frame(root, spec["center"], t, offline), itertools.chain(*epochs)
        )
    )
    row = {
        "id": sha(json.dumps(spec, sort_keys=True).encode()),
        "center": spec["center"],
        "frames": [rec for rec, _ in results],
        "status": "incomplete",
    }
    eligible = []
    for part in [results[: len(epochs[0])], results[len(epochs[0]) :]]:
        possible = []
        for triple in itertools.combinations([x for x in part if x[1] is not None], 3):
            times = [v[0]["mjd_utc"] for v in triple]
            if (
                np.min(np.diff(times)) * 1440 >= 8
                and (times[-1] - times[0]) * 24 >= 0.5
            ):
                possible.append(triple)
        eligible.append(possible)
    for left, right in itertools.product(*eligible):
        mask = np.logical_and.reduce([m for _, m in left + right])
        if mask.sum() < 500:
            continue
        row.update(
            status="geometry_ready",
            common_sites=int(mask.sum()),
            selected=[v[0]["sha256"] for v in left + right],
            nights=[int(left[0][0]["mjd_utc"]), int(right[0][0]["mjd_utc"])],
        )
        break
    return row


def validate_cache(root, inventory, specs):
    """A resume may add missing downloads but may never silently replace evidence."""
    if inventory["selection"] != sha((root / "selection.json").read_bytes()):
        raise ValueError("selection mismatch")
    if len(inventory["blocks"]) > len(specs):
        raise ValueError("extra blocks")
    for i, row in enumerate(inventory["blocks"]):
        if row["id"] != sha(json.dumps(specs[i], sort_keys=True).encode()):
            raise ValueError("block order changed")
        for rec in row["frames"]:
            if "sha256" in rec:
                path = root / (sha(rec["url"].encode()) + ".fits")
                if sha(path.read_bytes()) != rec["sha256"]:
                    raise ValueError("cached frame changed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    root = args.root.resolve()
    if root.is_relative_to(Path(__file__).resolve().parents[3]):
        raise SystemExit("keep private inventories outside the repository")
    os.umask(0o077)
    history, positions, cats = plan(root, args.offline)
    if not history["used"] or not history["fields"]:
        raise ValueError("missing earlier exposures")
    specs = choose(history, positions, cats)
    freeze = root / "selection.json"
    source = sha((root / "history.json").read_bytes())
    current = {"rule": RULE, "history": source, "choices": specs}
    if freeze.exists():
        if read(freeze) != json.loads(json.dumps(current)):
            raise ValueError("input roster changed")
    else:
        if args.offline or not all(cats):
            raise SystemExit("incomplete sky metadata")
        save(freeze, current)
    out = root / "inventory.json"
    prior = read(out) if out.exists() else None
    if prior:
        validate_cache(root, prior, specs)
    if args.offline:
        if not prior:
            raise SystemExit("no acquisition to replay")
        specs = specs[: len(prior["blocks"])]
    inventory = {
        "instrument": "PS1 GPC1 DR2 warps",
        "rule": RULE,
        "selection": sha(freeze.read_bytes()),
        "production_eligible": False,
        "ztf_blocks": 0,
        "fields": len(positions),
        "candidate_pairs": len(current["choices"]),
        "blocks": [],
    }
    seen = set()
    with ThreadPoolExecutor(3) as pool:
        for spec in specs:
            row = block(root, spec, pool, args.offline)
            if row["status"] == "geometry_ready":
                if seen.intersection(row["nights"]):
                    raise ValueError("night reuse")
                seen.update(row["nights"])
            inventory["blocks"].append(row)
            inventory["geometry_ready"] = len(seen) // 2
            if not args.offline and (
                not prior or len(inventory["blocks"]) >= len(prior["blocks"])
            ):
                save(out, inventory)
            print(len(inventory["blocks"]), inventory["geometry_ready"], flush=True)
            if len(seen) // 2 >= TARGET and (
                not prior or len(inventory["blocks"]) >= len(prior["blocks"])
            ):
                break
    if args.offline and prior != inventory:
        raise ValueError("image replay failed")


if __name__ == "__main__":
    main()
