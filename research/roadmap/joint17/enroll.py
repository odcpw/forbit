"""Freeze a spatially separated cohort and acquire only its original public inputs."""

import argparse
import hashlib
import hmac
import json
import secrets
import sqlite3
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "harmonic"
sys.path.insert(0, str(PRIOR))
from prepare import LIMIT, observed

N = 384


def read(p):
    return json.loads(p.read_bytes())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write(p, obj):
    with p.open("x") as f:
        json.dump(obj, f, sort_keys=True, separators=(",", ":"), allow_nan=False)
        f.write("\n")


def key(seed, label):
    return hmac.new(seed, label.encode(), hashlib.sha256).hexdigest()


def snapshot(database):
    with sqlite3.connect(database.as_uri() + "?mode=ro", uri=True) as c:
        print(
            json.dumps(
                c.execute("""
            SELECT s.kic, s.ra, s.dec,
              (s.mag BETWEEN 11 AND 15 AND s.quarters>=15 AND s.planets='[]'),
              EXISTS(SELECT 1 FROM screens WHERE kic=s.kic)
              OR EXISTS(SELECT 1 FROM trials WHERE kic=s.kic)
              OR EXISTS(SELECT 1 FROM watchlist WHERE kic=s.kic)
            FROM stars s ORDER BY s.kic
        """).fetchall(),
                allow_nan=False,
            )
        )


def sphere(coords):
    a, b = np.deg2rad(coords).T
    return np.column_stack((np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)))


def select(w, seed):
    prior = set(read(w / "exclude.json"))
    old, pool = [], {}
    for k, ra, dec, good, used in read(w / "snapshot.json"):
        if used or k in prior:
            old.append((ra, dec))
        elif good:
            pool[k] = (ra, dec)
    old.extend(read(w / "fields.json"))
    min_chord = 2 * np.sin(np.deg2rad(60 / 3600) / 2)
    xyz = sphere(list(pool.values()))
    distance = cKDTree(sphere(old)).query(xyz)[0]
    valid = {k: x for k, x, d in zip(pool, xyz, distance, strict=True) if d > min_chord}
    selected = {}
    for k in sorted(valid, key=lambda k: key(seed, "roster/" + k)):
        if selected and np.any(
            np.linalg.norm(np.array(list(selected.values())) - valid[k], axis=1)
            <= min_chord
        ):
            continue
        selected[k] = valid[k]
        if len(selected) == N:
            return list(selected), len(valid)
    raise ValueError("not enough fresh positions")


def commitment(w):
    return {
        file: sha(w / file)
        for file in (
            "snapshot.json",
            "exclude.json",
            "fields.json",
            "seed",
            "selection.json",
        )
    }


def verify(w):
    lock = read(HERE / "enrollment.json")
    if lock["inputs"] != commitment(w) or lock["code"] != sha(Path(__file__)):
        raise ValueError("changed enrollment")
    if lock["reader"] != sha(PRIOR / "prepare.py"):
        raise ValueError("changed KBONUS reader")
    chosen = read(w / "selection.json")
    if len(chosen) != N or len(set(chosen)) != N:
        raise ValueError("bad sample size or duplicated KIC")
    return chosen


def freeze(w):
    if (w / "cache").exists() or (HERE / "enrollment.json").exists():
        raise ValueError("already started")
    seed = secrets.token_bytes(32)
    with (w / "seed").open("xb") as f:
        f.write(seed)
    chosen, eligible = select(w, seed)
    write(w / "selection.json", chosen)
    write(
        HERE / "enrollment.json",
        {
            "inputs": commitment(w),
            "code": sha(Path(__file__)),
            "reader": sha(PRIOR / "prepare.py"),
            "eligible": eligible,
            "enrolled": N,
        },
    )


def acquire(w):
    chosen = verify(w)
    cache = w / "cache"
    cache.mkdir(exist_ok=True)
    if (w / "acquisition.json").exists():
        raise ValueError("closed acquisition")

    def fetch(k):
        p = cache / (k + ".fits")
        z = f"{int(k):09d}"
        url = (
            f"https://archive.stsci.edu/hlsps/kbonus-bkg/lcs/{z[:4]}/{z}/"
            f"hlsp_kbonus-bkg_kepler_kepler_kic-{z}_kepler_v1.0_lc.fits"
        )
        req = Request(
            url,
            headers={
                "Range": f"bytes=0-{LIMIT - 1}",
                "User-Agent": "fOrbit/Kepler-contrast-research",
            },
        )
        for attempt in range(3):
            try:
                if p.is_file():
                    observed(p, k)
                else:
                    with urlopen(req, timeout=90) as r:
                        if r.status == 206 and not r.headers.get(
                            "Content-Range", ""
                        ).startswith("bytes 0-"):
                            raise ValueError("wrong byte range")
                        raw = r.read(LIMIT)
                    part = p.with_suffix(".part")
                    part.write_bytes(raw)
                    observed(part, k)
                    part.replace(p)
                return sha(p)
            except (OSError, ValueError, KeyError, IndexError) as error:
                if attempt < 2:
                    delay = (
                        30
                        if isinstance(error, HTTPError) and error.code in (429, 503)
                        else 3
                    )
                    time.sleep(delay * (attempt + 1))
        return None

    got = []
    with ThreadPoolExecutor(3) as pool:
        for receipt in pool.map(fetch, chosen):
            got.append(receipt)
            if len(got) % 16 == 0:
                print("Processed", len(got), "missing", got.count(None), flush=True)
    write(w / "acquisition.json", got)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["snapshot", "freeze", "acquire"])
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    {"snapshot": snapshot, "freeze": freeze, "acquire": acquire}[args.action](
        args.path.resolve()
    )
