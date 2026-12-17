"""Separate real binary challenge. Keep labels, seed and identities off the scorer."""

import argparse
import csv
import gzip
import math
import secrets
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "competing"))
import reference as ref

read, sha, write = ref.read, ref.sha, ref.write
FILES = ("sources.txt", "nss.csv.gz", "cu7.csv", "keb.csv")
CAPS = {"rv": 12, "eclipse": 44, "short": 8, "middle": 8, "long": 8}


def match(record, period, divisor):
    """Compare a single locked choice. Only 'exact' credits an assigned short clock."""
    ref_p = record["period"]
    tol = max(0.0002, 3 * record["error"] / ref_p)
    p = float(period or 0)
    if p < 0 or not math.isfinite(p):
        raise ValueError("invalid period")
    if divisor is not None and (int(divisor) != divisor or not 2 <= divisor <= 64):
        raise ValueError("invalid divisor")
    short = p / int(divisor) if divisor is not None else 0
    return {
        "multiple": any(abs(p / (n * ref_p) - 1) <= tol for n in range(2, 65)),
        "exact": abs(short / ref_p - 1) <= tol,
        "half": abs(2 * short / ref_p - 1) <= tol,
        "double": abs(short / (2 * ref_p) - 1) <= tol,
        "kepler_exact": abs(short / record["kepler"] - 1) <= 0.0002,
        "tol": tol,
    }


def hosts(work):
    rows = read(work.parent / "snapshot.json")
    exclude = set(read(work.parent / "selection.json")) | set(
        read(work.parent / "exclude.json")
    )
    avoid = read(work.parent / "fields.json") + [
        s[1:3] for s in rows if s[4] or s[0] in exclude
    ]
    sky = cKDTree(ref.sphere(avoid))
    positions = dict(
        zip([s[0] for s in rows], ref.sphere([s[1:3] for s in rows]), strict=True)
    )
    with (work / "keb.csv").open() as f:
        records = list(
            csv.DictReader(x.removeprefix("#") for x in f if not x.startswith("##"))
        )
    counts = Counter(r["KIC"] for r in records)
    pool = {
        r["KIC"]: float(r["period"])
        for r in records
        if counts[r["KIC"]] == 1
        and r["KIC"] in positions
        and float(r["GLon"] or 0) > 0
        and 1 <= float(r["period"] or 0) <= 30
        and 0 < float(r["period_err"] or "inf") <= 0.0002 * float(r["period"])
    }
    coords = {
        r["KIC"]: (float(r["GLon"]), float(r["GLat"]))
        for r in records
        if r["KIC"] in pool
    }
    xyz = SkyCoord(
        *np.asarray(list(coords.values())).T, unit="deg", frame="galactic"
    ).icrs.cartesian.xyz.value.T
    kept = {
        k: pool[k]
        for k, x in zip(coords, xyz, strict=True)
        if np.linalg.norm(x - positions[k]) <= 2 * math.sin(math.radians(2 / 3600) / 2)
        and sky.query(positions[k])[0] > ref.CHORD
    }
    return positions, {
        g: (k, kept[k]) for g, k in ref.ids(work / "sources.txt").items() if k in kept
    }


def velocity(r):
    kind = r["nss_solution_type"]
    masks = {"SB1": ("127", "0"), "SB2": ("255", str(1 << 23))}
    return (
        (r["bit_index"], r["flags"]) == masks.get(kind)
        and r["phot_g_n_obs"] == r["phot_g_n_good_obs"] == "null"
        and int(r["rv_n_good_obs_primary"]) >= 12
        and (kind != "SB2" or int(r["rv_n_good_obs_secondary"]) >= 12)
        and float(r["significance"]) >= 15
        and float(r["efficiency"]) >= 0.2
        and abs(float(r["goodness_of_fit"])) <= 5
        and float(r["conf_spectro_period"]) >= 0.99
        and 1 <= float(r["period"]) <= 30
        and 0 < float(r["period_error"]) <= 0.0005 * float(r["period"])
    )


def candidates(work, sources):
    orbits = defaultdict(list)
    with gzip.open(work / "nss.csv.gz", "rt") as f:
        rows = csv.reader(x for x in f if not x.startswith("#"))
        header = next(rows)
        idx = header.index("source_id")
        for row in rows:
            if row[idx] in sources:
                orbits[row[idx]].append(dict(zip(header, row, strict=True)))
    with (work / "cu7.csv").open() as f:
        cu7 = {}
        for r in csv.DictReader(f):
            g = r["source_id"]
            if g in cu7:
                raise ValueError("duplicate eclipse")
            cu7[g] = r
    for g, (k, kp) in sources.items():
        record = {"source": g, "kic": k, "kepler": kp}
        if len(orbits[g]) == 1 and velocity(orbits[g][0]):
            r = orbits[g][0]
            yield dict(
                record,
                group="rv",
                period=float(r["period"]),
                error=float(r["period_error"]),
            )
        elif g in cu7:
            r = cu7[g]
            freq = float(r["frequency"])
            err = float(r["frequency_error"] or 0)
            if (
                1 / 30 <= freq <= 1
                and 0 < err <= 0.0001 * freq
                and float(r["global_ranking"]) >= 0.4
                and float(r["derived_primary_ecl_depth"] or 0) > 0
            ):
                yield dict(
                    record, group="eclipse", period=1 / freq, error=err / freq**2
                )
        elif kp >= 5 and not orbits[g]:
            band = "short" if kp < 8 else "middle" if kp < 16 else "long"
            yield dict(record, group="kepler", band=band, period=kp, error=0)


def choose(work, seed):
    positions, sources = hosts(work)
    pools = defaultdict(list)
    for r in candidates(work, sources):
        pools[r.get("band", r["group"])].append(r)
    chosen, taken = {}, []
    for group, cap in CAPS.items():
        ordered = sorted(
            pools[group],
            key=lambda r: (r["period"] < 2, ref.key(seed, "select/" + r["kic"])),
        )
        count = 0
        for r in ordered:
            k = r["kic"]
            if any(np.linalg.norm(positions[k] - x) <= ref.CHORD for x in taken):
                continue
            chosen[ref.key(seed, "reference/" + k)] = r
            taken.append(positions[k])
            count += 1
            if count == cap:
                break
    return chosen


def commitment(work):
    lock = read(HERE / "enrollment.json")
    for name in ("snapshot.json", "selection.json", "fields.json", "exclude.json"):
        if sha(work.parent / name) != lock["inputs"][name]:
            raise ValueError("main cohort changed")
    if sha(work / "nss.csv.gz") != ref.NSS:
        raise ValueError("Gaia DR3 orbit snapshot")
    return {
        "catalogues": {name: sha(work / name) for name in FILES},
        "source": sha(Path(__file__)),
        "reader": sha(Path(ref.__file__)),
        "enrollment": sha(HERE / "enrollment.json"),
        "seed": sha(work / "seed"),
        "key": sha(work / "key.json"),
        "counts": dict(Counter(r["group"] for r in read(work / "key.json").values())),
    }


def freeze(work):
    if (work / "packet").exists() or (work / "cache").exists():
        raise ValueError("already acquired")
    seed = secrets.token_bytes(32)
    chosen = choose(work, seed)
    with (work / "seed").open("xb") as f:
        f.write(seed)
    write(work / "key.json", chosen)
    lock = commitment(work)
    write(work / "commitment.json", lock)
    print(lock["counts"])


def locked(work):
    if commitment(work) != read(work / "commitment.json"):
        raise ValueError("changed reference commitment")
    return read(work / "key.json")


def receipt(work):
    return {
        "commitment": sha(work / "commitment.json"),
        "inputs": sha(work / "acquisition.json"),
        "tasks": sha(work / "packet/tasks.json"),
        "key": sha(work / "key.json"),
        "available": sum(bool(v) for v in read(work / "packet/tasks.json").values()),
        "counts": read(work / "commitment.json")["counts"],
    }


def acquire(work):
    records = locked(work)
    packet = work / "packet"
    (work / "cache").mkdir(exist_ok=True)
    packet.mkdir()
    tasks, archives = {}, {}

    def retrieve(token):
        path, ok = ref.fetch(work, records[token]["kic"])
        return (
            token,
            sha(path) if path else None,
            ref.package(path, packet / (token + ".npz")) if ok else None,
        )

    with ThreadPoolExecutor(2) as pool:
        for token, source, task in pool.map(retrieve, sorted(records)):
            archives[token] = source
            tasks[token] = task
            print("Retrieved", len(tasks), flush=True)
    write(work / "acquisition.json", archives)
    write(packet / "tasks.json", tasks)
    write(work / "receipt.json", receipt(work))


def verify(work):
    records = locked(work)
    if records != choose(work, (work / "seed").read_bytes()):
        raise ValueError("selection did not reproduce")
    if receipt(work) != read(work / "receipt.json"):
        raise ValueError("packet receipt changed")
    tasks = read(work / "packet/tasks.json")
    archives = read(work / "acquisition.json")
    if records.keys() != tasks.keys() or tasks.keys() != archives.keys():
        raise ValueError("reference membership")
    for token, r in records.items():
        if (
            archives[token]
            and sha(work / "cache" / (r["kic"] + ".fits")) != archives[token]
        ):
            raise ValueError("reference photometry changed")
        if tasks[token] and sha(work / "packet" / (token + ".npz")) != tasks[token]:
            raise ValueError("input changed")
    print(receipt(work))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["freeze", "acquire", "verify"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    globals()[args.action](args.work.resolve())
