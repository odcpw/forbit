"""Collect and validate public physical-attribution inputs without scoring event depths."""

import argparse
import csv
import hashlib
import json
import math
import os
import secrets
import sys
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source="
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?"
PS = "select hostname,tic_id,gaia_dr3_id,ra,dec,pl_orbper,pl_tranmid,pl_trandur,disc_year,disc_facility,pl_refname from ps where default_flag=1 and tran_flag=1"
TOI = "select toi,tid,ra,dec,pl_orbper,pl_trandurh,pl_tranmid,tfopwg_disp from toi"
TABLES = {
    "tks.tsv": "J/ApJS/272/32",
    "eb.tsv": "J/ApJS/280/26",
    "asas.tsv": "J/MNRAS/517/2190",
    "tess.tsv": "J/ApJS/258/16",
}
URLS = {k: VIZ + v + "&-out.max=unlimited&-out.all" for k, v in TABLES.items()} | {
    k: TAP + urlencode({"query": v, "format": "csv"})
    for k, v in (("nasa.csv", PS), ("toi.csv", TOI))
}
RAD = np.pi / 648000


def sha(b):
    return hashlib.sha256(b).hexdigest()


def save(path, obj):
    path = Path(path)
    tmp = path.with_name(path.name + ".part")
    tmp.write_text(json.dumps(obj, allow_nan=False, sort_keys=True, indent=1) + "\n")
    tmp.replace(path)


def fetch(path, url, cap, timeout=75):
    if path.is_file():
        return path.read_bytes()
    with urlopen(
        Request(url, headers={"User-Agent": "fOrbit public observation reserve/0.1"}),
        timeout=timeout,
    ) as r:
        b = r.read(cap + 1)
        if (
            not b
            or len(b) > cap
            or (
                r.headers.get("content-length")
                and len(b) != int(r.headers["content-length"])
            )
        ):
            raise ValueError("incomplete or oversized transfer")
        if b.lstrip().startswith(b"<"):
            raise ValueError("unexpected markup")
    return b


def store(path, data):
    if not path.exists():
        tmp = path.with_name(path.name + ".part")
        tmp.write_bytes(data)
        tmp.replace(path)


def sources(root, offline=False):
    receipt = root / "receipts.json"
    old = json.loads(receipt.read_bytes()) if receipt.exists() else {}
    for name, url in URLS.items():
        path = root / name
        if offline and (not path.is_file() or name not in old):
            raise ValueError("missing frozen input")
        data = fetch(path, url, 40_000_000, 170)
        if name in TABLES:
            if (
                ("#Name: " + TABLES[name] + "\n").encode() not in data
                or b"\n#ERROR" in data
                or not data.endswith(b"\n")
            ):
                raise ValueError("wrong catalogue")
        elif (
            data.splitlines()[0].decode()
            != (PS if name == "nasa.csv" else TOI).split()[1]
        ):
            raise ValueError("unexpected archive schema")
        info = {"bytes": len(data), "sha256": sha(data), "url": url}
        if name in old and old[name] != info:
            raise ValueError("frozen source mismatch")
        store(path, data)
        old[name] = info
        if not offline:
            save(receipt, old)
    return old


def rows(root, name, table, expected):
    active = False
    found = 0
    with (root / name).open() as fp:
        for line in fp:
            if line.startswith("#Name: "):
                active = line.strip().endswith("/" + table)
            if active and line.startswith("recno\t"):
                keys = line.strip().split("\t")
                next(fp)
                next(fp)
                for x in fp:
                    if not x.strip() or x.startswith("#"):
                        break
                    found += 1
                    yield dict(
                        zip(
                            keys,
                            [v.strip() for v in x.rstrip("\n").split("\t")],
                            strict=True,
                        )
                    )
                break
    if found != expected:
        raise ValueError("catalogue length mismatch")


def sky(ra, dec):
    r, d = np.deg2rad([float(ra), float(dec)])
    if not 0 <= r < 2 * np.pi or not abs(d) <= np.pi / 2:
        raise ValueError("invalid sky position")
    return np.array([np.cos(r) * np.cos(d), np.sin(r) * np.cos(d), np.sin(d)])


def group(table, key):
    groups = defaultdict(list)
    for row in table:
        groups[row[key]].append(row)
    return groups


def valid(r):
    try:
        return (
            math.isfinite(float(r["RVel"]))
            and math.isfinite(float(r["e_RVel"]))
            and float(r["e_RVel"]) > 0
        )
    except ValueError:
        return False


def planets(root):
    stars = list(rows(root, "tks.tsv", "stars", 86))
    rv = group(rows(root, "tks.tsv", "tksxxrvs", 9204), "TKS")
    with (root / "toi.csv").open() as f:
        by_toi = defaultdict(set)
        for r in csv.DictReader(f):
            by_toi[r["toi"].split(".")[0]].add(r["tid"])
    with (root / "nasa.csv").open() as f:
        ps = group(csv.DictReader(f), "tic_id")
    for star in stars:
        tics = by_toi[star["TOI"]]
        if len(tics) != 1:
            continue
        tic = next(iter(tics))
        pos = sky(star["_RA"], star["_DE"])
        periods = []
        for p in ps.get("TIC " + tic, []):
            if (
                p["pl_orbper"]
                and p["pl_tranmid"]
                and np.linalg.norm(sky(p["ra"], p["dec"]) - pos) < 3 * RAD
            ):
                periods.append(
                    (float(p["pl_orbper"]), float(p["pl_tranmid"]), p["gaia_dr3_id"])
                )
        if not periods:
            continue
        dates = defaultdict(set)
        rvs = [r for r in rv[star["TKS"]] if valid(r)]
        for r in rvs:
            d = float(r["BJD"])
            if not math.isfinite(d) or d < 2_450_000:
                raise ValueError("invalid BJD")
            dates[r["Inst"]].add(d)
        yield {
            "source": star["TKS"],
            "role": "planet",
            "tic": tic,
            "ra": float(star["_RA"]),
            "dec": float(star["_DE"]),
            "ephemerides": periods,
            "rv_rows": [int(r["recno"]) for r in rvs],
            "epochs": {i: len(t) for i, t in dates.items()},
            "eight_dates": any(len(t) >= 8 for t in dates.values()),
        }


def binaries(root):
    eb = group(rows(root, "eb.tsv", "table1", 51033), "LAMOST")
    locs = [sky(r[0]["RAdeg"], r[0]["DEdeg"]) for r in eb.values()]

    def cross(name, table, n):
        df = list(rows(root, name, table, n))
        tree = cKDTree([sky(x["RAJ2000"], x["DEJ2000"]) for x in df])
        return [
            df[i[0]] if len(i) == 1 else None
            for i in tree.query_ball_point(locs, r=2 * RAD)
        ]

    asas = cross("asas.tsv", "table", 35576)
    tess = cross("tess.tsv", "tess-ebs", 4584)
    for (key, visits), a, t in zip(eb.items(), asas, tess, strict=True):
        rvs = [x for x in visits if valid(x)]
        if not a or not rvs or not all(x["Type"] == "EA" for x in visits):
            continue
        period = float(a["Per"])
        if (
            not period > 0
            or not a["t0"]
            or not all(
                x["Period"] and abs(float(x["Period"]) / period - 1) < 0.001
                for x in visits
            )
        ):
            continue
        if t and (not t["Per"] or abs(float(t["Per"]) / period - 1) >= 0.001):
            continue
        if len({x["MJD"] for x in visits}) > 1:
            raise ValueError("recheck LAMOST time column before use")
        yield {
            "source": key,
            "role": "binary",
            "tic": t["TIC"] if t else None,
            "ra": float(a["RAJ2000"]),
            "dec": float(a["DEJ2000"]),
            "asas": a["ID"],
            "period": period,
            "rv_rows": [int(r["recno"]) for r in rvs],
            "eight_dates": False,
        }


def select(root, seed):
    path = root / "exclusions.json"
    prior = json.loads(path.read_bytes()) if path.is_file() else []
    points = [sky(ra, dec) for ra, dec in prior]
    tree = cKDTree(points) if points else None
    accepted = []
    stats = Counter()
    for row in sorted(
        [*planets(root), *binaries(root)],
        key=lambda r: sha((seed + r["source"]).encode()),
    ):
        ra, dec = row["ra"], row["dec"]
        q = sky(ra, dec)
        beta = math.degrees(
            math.asin(
                q
                @ np.array(
                    [0, -math.sin(math.radians(23.439)), math.cos(math.radians(23.439))]
                )
            )
        )
        if (260 < ra < 325 and 25 < dec < 65) or abs(beta) < 18:
            stats["field_or_ecliptic"] += 1
            continue
        if tree and tree.query(q)[0] <= 360 * RAD:
            stats["previous"] += 1
            continue
        if any(
            np.linalg.norm(sky(x["ra"], x["dec"]) - q) <= 360 * RAD for x in accepted
        ):
            stats["neighbour"] += 1
            continue
        accepted.append(dict(row, latitude=beta))
    if not accepted:
        raise ValueError("empty observation reserve")
    return {
        "scenes": accepted,
        "excluded": dict(stats),
        "previous_count": len(prior),
        "previous_sha": sha(path.read_bytes()) if prior else None,
    }


def verify(folder, info):
    name = info.get("file", info.get("name"))
    if (
        not name
        or Path(name).name != name
        or sha((folder / name).read_bytes()) != info["sha256"]
    ):
        raise ValueError("observation checksum mismatch")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--images", type=int, help="maximum pilot hosts per stratum")
    parser.add_argument(
        "--dr11",
        action="store_true",
        help="request dated spectra for the selected binary systems",
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="verify frozen files and recompute the inventory without contacting archives",
    )
    opt = parser.parse_args()
    os.umask(0o077)
    root = opt.root.resolve()
    if HERE.parents[3] in root.parents or root == HERE.parents[3]:
        raise ValueError("private reserve must be outside repository")
    if not opt.offline:
        root.mkdir(exist_ok=True, parents=True)
    inventory = root / "inventory.json"
    prior = json.loads(inventory.read_bytes()) if inventory.exists() else {}
    if opt.offline and not prior:
        raise ValueError("no frozen inventory")
    for name, digest in prior.get("sha256", {}).items():
        if not (root / name).is_file() or sha((root / name).read_bytes()) != digest:
            raise ValueError("changed private manifest")
    images = opt.images if opt.images is not None else prior.get("requested_images", 0)
    if (
        images < 0
        or images > 20
        or ("images" in prior and prior.get("requested_images", images) != images)
    ):
        raise ValueError("choose 1 to 20 hosts per group once in a fresh directory")
    dr11 = opt.dr11 or "dr11" in prior
    if opt.offline and (
        images != prior.get("requested_images") or dr11 != ("dr11" in prior)
    ):
        raise ValueError("cannot expand offline")
    receipt = sources(root, opt.offline)
    seed = root / "selection.key"
    if not seed.exists() and not opt.offline:
        seed.write_text(secrets.token_hex(32))
    candidates = select(root, seed.read_text())
    roster = root / "roster.json"
    if roster.exists():
        previous = json.loads(roster.read_bytes())
        # BLAS and libm can round the derived ecliptic latitude differently.
        # Require exact membership, ordering and catalogue fields everywhere.
        for old, new in zip(previous["scenes"], candidates["scenes"], strict=True):
            if abs(old["latitude"] - new["latitude"]) <= 1e-10:
                new["latitude"] = old["latitude"]
        if previous != json.loads(json.dumps(candidates)):
            raise ValueError("selection changed")
    elif not opt.offline:
        save(roster, candidates)
    else:
        raise ValueError("missing roster")
    report = {
        "bytes": sum(x["bytes"] for x in receipt.values()),
        "excluded": candidates["excluded"],
        "previous_count": candidates["previous_count"],
        "status": "quarantined",
        "admitted": 0,
        "requested_images": images,
    }
    for role in ("planet", "binary"):
        entries = [x for x in candidates["scenes"] if x["role"] == role]
        report[role] = {
            "scenes": len(entries),
            "rv_rows": sum(len(r["rv_rows"]) for r in entries),
            "eight_dates": sum(r["eight_dates"] for r in entries),
            "tic": sum(bool(r["tic"]) for r in entries),
        }
    files = ["receipts.json", "roster.json"]
    if images:
        import anchors
        import pixels

        report["images"] = pixels.collect(
            root, candidates["scenes"], images, offline=opt.offline
        )
        report["astrometry"] = anchors.collect(
            root, candidates["scenes"], images, offline=opt.offline
        )
        report["pilot_bytes"] = sum(
            p.stat().st_size for p in (root / "pilot").iterdir() if p.is_file()
        )
        files += ["pilot/exposures.json", "pilot/anchors.json"]
    if dr11:
        import anchors

        report["dr11"] = anchors.dr11(root, candidates["scenes"], offline=opt.offline)
        report["spectra_bytes"] = sum(
            p.stat().st_size for p in (root / "spectra").iterdir() if p.is_file()
        )
        files += ["spectra/spectra.json"]
    if opt.offline:
        if set(prior.get("sha256", {})) != set(files):
            raise ValueError("missing manifest hashes")
        if report != {k: v for k, v in prior.items() if k != "sha256"}:
            raise ValueError("inventory mismatch")
    else:
        save(
            inventory,
            {**report, "sha256": {n: sha((root / n).read_bytes()) for n in files}},
        )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
