"""New disjoint PS1 fields for a development-only orbit recovery pilot."""

import argparse
import itertools
import json
import os
import secrets
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path
from urllib.parse import urlencode

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "round-five/motion"), str(ROOT / "round-six/motion")]
from collect import BASE, EPOCH, catalogue, direction, read, roster, save, sha
from plan import acquire, plan


def selection(base, root, online):
    old_summary = read(ROOT / "round-five/summary.json")
    if (
        sha((base / "inventory.json").read_bytes())
        != old_summary["ledger_sha256"]["motion/inventory.json"]
        or sha((base / "selection.json").read_bytes())
        != read(base / "inventory.json")["selection"]
    ):
        raise ValueError("round-five snapshot mismatch")
    history = read(base / "history.json")
    previous = roster(history, (base / "seed").read_text())
    seen = {(date.fromisoformat(x[2]) - EPOCH).days for x in history["used"]} | {55560}
    attempts = read(base / "selection.json")
    if sha((base / "history.json").read_bytes()) != attempts["history"]:
        raise ValueError("inconsistent reference history")
    for block in attempts["choices"]:
        if previous[block["index"]] != block["center"]:
            raise ValueError("changed pointings")
        seen.update(int(x[0]) for night in block["epochs"] for x in night)
    key = root / "seed"
    if not key.exists() and online:
        with key.open("x") as f:
            f.write(secrets.token_hex(32))
    history["used"].extend(previous)
    centers = roster(history, key.read_text())
    with ThreadPoolExecutor(2) as pool:
        catalogs = list(pool.map(lambda p: catalogue(root, p, not online), centers))
    if not all(catalogs):
        raise ValueError("missing pointing metadata, retry with same private cache")
    return centers, catalogs, seen


CAP = 960 * 2**20


def choose(base, root, online):
    centers, catalogs, seen = selection(base, root, online)
    new = read(root / "recent.json")
    seen.update((date.fromisoformat(s) - EPOCH).days for _, _, s in new["used"])
    previous = np.stack([direction(p[:2]) for p in new["used"]])
    candidates = []
    ob = np.deg2rad(23.4393)
    pole = np.array([0, -np.sin(ob), np.cos(ob)])
    for pos, cat in zip(centers, catalogs, strict=True):
        loc = direction(pos)
        if abs(pole @ loc) < np.sin(np.deg2rad(12)) or np.any(
            previous @ loc >= np.cos(np.radians(11))
        ):
            continue
        nights = cat["nights"]
        for a, b in itertools.combinations(sorted(nights), 2):
            if b - a > 2 or seen.intersection((a, b)):
                continue
            frames = nights[a] + nights[b]
            span = 24 * (frames[-1][0] - frames[0][0]) + 0.1
            speed = 8 if b - a == 1 else 5
            size = plan(span, speed)
            cap = size["six_file_cap_bytes"] // 6
            candidates.append(
                (
                    span,
                    {
                        "center": pos,
                        "dates": [a, b],
                        "width": size["side_pixels"],
                        "rate": speed,
                        "rows": frames,
                        "cap": cap,
                    },
                )
            )
    used = set()
    selected = []
    size = 0
    for _, item in sorted(candidates, key=lambda x: x[0]):
        key = tuple(item["center"])
        if key in used or seen.intersection(item["dates"]):
            continue
        bound = item["cap"] * len(item["rows"])
        if size + bound > CAP:
            continue
        size += bound
        used.add(key)
        selected.append(item)
        seen.update(item["dates"])
    return {
        "choices": selected,
        "prior": sha((base / "selection.json").read_bytes()),
        "recent": sha((root / "recent.json").read_bytes()),
        "catalogues": [c["sha256"] for c in catalogs],
        "byte_cap": size,
    }


def frame(root, item, row, online):
    url = (
        BASE
        + "fitscut.cgi?"
        + urlencode(
            {
                "ra": item["center"][0],
                "dec": item["center"][1],
                "size": item["width"],
                "format": "fits",
                "red": row[2],
            },
            safe="/",
        )
    )
    path = root / (sha(url.encode()) + ".fits")
    if online:
        try:
            acquire(path, url, item["cap"])
        except OSError as e:
            if getattr(e, "code", 0) in (429, 503):
                raise RuntimeError("throttled") from None
            return None
    if not path.is_file():
        return None
    data = path.read_bytes()
    if not 0 < len(data) <= item["cap"]:
        raise ValueError("incorrect image size")
    return {"file": path.name, "sha256": sha(data), "bytes": len(data)}


def collect(base, root, online):
    os.umask(0o077)
    if (
        root.is_relative_to(ROOT.parent)
        or root.is_relative_to(base)
        or base.is_relative_to(root)
    ):
        raise ValueError("new private directory required")
    ledger = root / "receipts.json"
    if ledger.exists():
        online = False
    spec = choose(base, root, online)
    path = root / "selection.json"
    if not path.exists() and online:
        save(path, spec)
    if read(path) != json.loads(json.dumps(spec)):
        raise ValueError("selection changed")
    print(
        "Selected",
        len(spec["choices"]),
        "disjoint two-night fields. Max MiB",
        spec["byte_cap"] // 2**20,
        file=sys.stderr,
        flush=True,
    )
    results = []
    with ThreadPoolExecutor(3) as pool:
        for item in spec["choices"]:
            row = list(
                pool.map(lambda r, b=item: frame(root, b, r, online), item["rows"])
            )
            results.append(row)
            print(
                "Attempted",
                len(results),
                "fields, images retrieved",
                sum(bool(x) for part in results for x in part),
                file=sys.stderr,
                flush=True,
            )
    digests = [p["sha256"] for field in results for p in field if p]
    if len(digests) != len(set(digests)):
        raise ValueError("reused product")
    inventory = {"fields": results, "selection": sha(path.read_bytes())}
    if online:
        save(ledger, inventory)
    if read(ledger) != inventory:
        raise ValueError("changed cached exposures")
    return spec["choices"], results


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--base", required=True, type=Path)
    p.add_argument("--root", required=True, type=Path)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    collect(a.base.resolve(), a.root.resolve(), a.fetch)
