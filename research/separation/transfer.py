"""Paired stress test with measured TESS residuals. Read-only on the station."""

import io
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from urllib.parse import parse_qs, urlparse
from zipfile import ZipFile

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "station")]
import challenge as c
import cutouts
import detector

N = 576
require = c.require


def roster(root):
    files, invalid = cutouts.inputs(root)
    require(not invalid, "invalid watch manifests")
    kept, xyz = [], np.empty((N, 3))
    for key, record in sorted(files.items()):
        q = parse_qs(urlparse(record["url"]).query)
        if q["sector"] != ["14"]:
            continue
        ra, dec = np.radians([float(q[s][0]) for s in ("ra", "dec")])
        unit = np.array(
            [np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
        )
        if np.any(xyz[: len(kept)] @ unit > np.cos(np.radians(240 / 3600))):
            continue
        # Establish structural eligibility before drawing any injection.
        try:
            grid, _, _ = background(root, key)
        except ValueError:
            continue
        if np.count_nonzero(grid < 27 * 48) < 900:
            continue
        xyz[len(kept)] = unit
        kept.append(key)
        if len(kept) == N:
            return kept
    raise ValueError("too few stamps")


def design(seed):
    counts = Counter()
    chosen = []
    for i in range(50000):
        _, label, _, _ = c.draw(seed, i)
        key = (
            label["kind"],
            label["faint"],
            label["contaminant"],
            label["separation"] < 1.2,
        )
        if counts[key] < (24 if key[0] == "target" else 12):
            counts[key] += 1
            chosen.append(i)
            if len(chosen) == N:
                return chosen
    raise ValueError("incomplete design")


def background(root, key):
    raw = cutouts.read_digest(root / "raw" / key)
    with ZipFile(io.BytesIO(raw)) as z:
        (member,) = z.infolist()
        require(member.file_size <= 25_000_000, "large stamp")
        data = z.read(member)
    with fits.open(io.BytesIO(data), memmap=False) as hd:
        require(hd[0].header["SECTOR"] == 14, "wrong sector")
        a = hd[1].data
        t = a["TIME"].astype(float)
        v, e = [a[k][:, 1:-1, 1:-1].astype(float) for k in ("FLUX", "FLUX_ERR")]
        ok = (a["QUALITY"] == 0) & np.isfinite(t)
        ok &= (np.isfinite(v) & np.isfinite(e) & (e > 0)).all((1, 2))
        require(v.shape[1:] == (7, 7) and ok.any(), "invalid data")
        t = t[ok]
        grid = np.rint((t - t[0]) / c.DT).astype(int)
        require(np.all(np.diff(grid) > 0), "ambiguous cadence mapping")
        return grid, 1800 * v[ok], 1800 * e[ok]


def one(job):
    root, key, seed, i = job
    grid, measured, uncertainty = background(root, key)
    name, (t, cube, error, xy, offsets, p, w) = c.observation(seed, i)
    _, a, b = np.intersect1d(np.floor(t / c.DT).astype(int), grid, return_indices=True)
    require(len(a) >= 600, "insufficient overlap")
    x = cube[a] + (measured[b] - np.median(measured[b], axis=0))
    sigma = np.hypot(error[a], uncertainty[b])
    decision = detector.forecast(t[a], x, sigma, xy, offsets[a], p, w)
    c.check(decision, p)
    return name, len(a), decision


def score(seed, rows):
    require(len(rows) == N, "incomplete forecasts")
    scores = {k: Counter() for k in c.ARMS}
    paired = {k: Counter() for k in c.ARMS[:-1]}
    for i, (name, n, forecast) in zip(design(seed), rows, strict=True):
        expected, label, _, _ = c.draw(seed, i)
        require(name == expected and n >= 600, "roster mismatch")
        c.check(forecast, label["period"])
        tags = {k: c.outcome(label, v) for k, v in forecast.items()}
        for k, tag in tags.items():
            scores[k][tag] += 1
            if tag == "correct":
                scores[k][label["contaminant"]] += 1
                scores[k]["close" if label["separation"] < 1.2 else "wide"] += 1
                scores[k]["faint" if label["faint"] else "bright"] += 1
        for k, pair in paired.items():
            if (tags[k] == "correct") != (tags["separated"] == "correct"):
                pair["losses" if tags[k] == "correct" else "wins"] += 1
    trial = scores["separated"]
    gates = {}
    for k in paired:
        other = scores[k]
        gates[k] = {"gain": trial["correct"] > other["correct"]}
        for key in ("quiet", "smooth", "binary", "close", "wide", "faint", "bright"):
            gates[k][key] = trial[key] >= other[key]
        for key in ("wrong_phase", "neighbor", "null"):
            gates[k][key] = trial[key] <= other[key]
    return {
        "hosts": N,
        "scores": scores,
        "paired": paired,
        "gates": gates,
        "promoted": False,
        "passed": all(all(g.values()) for g in gates.values()),
    }


def main(mode, *args):
    if mode == "roster":
        print(json.dumps(roster(Path(args[0]))))
        return
    seals = c.base.distinct(
        [
            (tag, h)
            for h, tag in (
                line.split()
                for line in (HERE / "seals.sha256").read_text().splitlines()
            )
        ]
    )

    def verify(raw, tag):
        require(c.base.digest(raw) == seals["transfer-" + tag], "changed " + tag)
        return raw

    if mode == "predict":
        seed = verify(sys.stdin.buffer.read(32), "seed")
        keys = json.loads(verify(sys.stdin.buffer.read(), "roster"))
        require(len(set(keys)) == len(keys) == N, "invalid roster")
        jobs = [
            (Path(args[0]), k, seed, i) for k, i in zip(keys, design(seed), strict=True)
        ]
        with ProcessPoolExecutor(4) as pool:
            print(
                json.dumps(
                    list(pool.map(one, jobs)),
                    separators=(",", ":"),
                    sort_keys=True,
                    allow_nan=False,
                )
            )
    elif mode == "score":
        seed = verify(
            bytes.fromhex((HERE / "retired-transfer.hex").read_text()), "seed"
        )
        raw = verify((HERE / "transfer-forecasts.json").read_bytes(), "forecasts")
        rows = json.loads(raw, object_pairs_hook=c.base.distinct)
        print(json.dumps(score(seed, rows), indent=2, sort_keys=True, allow_nan=False))
    else:
        raise ValueError("unknown command")


if __name__ == "__main__":
    main(*sys.argv[1:])
