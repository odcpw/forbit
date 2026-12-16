"""05/17. Join spectra to TESS by sky position alone. No periods or flux."""

import argparse
import re
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "round-eight/transfer"))
from spoc import INDEX, load, require, retrieve, sha, write

MIT = "https://tess.mit.edu/public/target_lists/2m/all_targets_S{:03d}_v1.csv"
SECTORS = range(1, 97)
ARCSEC = 180 * 3600 / np.pi


def digest(path):
    return sha(path.read_bytes())


def sky(x):
    a, d = np.radians(x).T
    return np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))


def catalogs(work):
    for s in SECTORS:
        for path, url in [
            (work / f"lists/{s:03}.csv", MIT.format(s)),
            (work / f"products/{s}.txt", INDEX + f"tesscurl_sector_{s}_lc.sh"),
        ]:
            if not path.exists():
                path.parent.mkdir(exist_ok=True)
                with urlopen(url, timeout=60) as res:
                    data = res.read()
                require(len(data) > 100000, "short list")
                path.write_bytes(data)


def plan(work):
    prior = load(work / "prior.json")
    refs = load(work / "roster.json")
    require(len({r["key"] for r in refs}) == len(refs), "repeated reference")
    require(not any("period" in r for r in refs), "unblinded input")
    rv = sky([[r["ra"], r["dec"]] for r in refs])
    stars, fields = [cKDTree(sky(prior[k])) for k in ("sky", "fields")]
    spectra = cKDTree(rv)
    excluded = set(prior["tic"])
    seen, used_keys, used_tics = [], set(), set()
    rows, count, lists = [], Counter(), {}
    for s in SECTORS:
        csv = work / f"lists/{s:03}.csv"
        txt = work / f"products/{s}.txt"
        lists[s] = [digest(csv), digest(txt)]
        names = dict(
            (int(k), f)
            for f, k in re.findall(
                rf"^curl -C - -L -o (tess\d{{13}}-s{s:04d}-(\d{{16}})-\d{{4}}-s_lc\.fits) ",
                txt.read_text(),
                re.M,
            )
        )
        # Preserve integer TICs. Positions on the MIT two-minute lists are in degrees.
        with csv.open() as stream:
            require(
                next(l for l in stream if not l.startswith("#")).strip()
                == "TICID,Camera,CCD,Tmag,RA,Dec",
                "target schema",
            )
            table = np.loadtxt(stream, delimiter=",", usecols=(0, 4, 5))
        require(len(names) > 4000 and np.max(table[:, 0]) < 2**53, "manifest")
        xyz = sky(table[:, 1:])
        neighbors = cKDTree(xyz).query(xyz, k=2)[0][:, 1] * ARCSEC
        d, idx = spectra.query(xyz, k=2)
        d *= ARCSEC
        possible = (d[:, 0] <= 3) & (d[:, 1] > 90) & (neighbors > 90)
        count["position_matches"] += int(possible.sum())
        # Hash within sector, with a distinct cap for unrelated control backgrounds.
        for control, eligible, limit in [
            (False, possible, 6),
            (True, (d[:, 0] > 360) & (neighbors > 90), 2),
        ]:
            taken = 0
            for i in sorted(
                np.flatnonzero(eligible),
                key=lambda j: sha(f"05-17/{s}/{int(table[j, 0])}".encode()),
            ):
                tic, v = int(table[i, 0]), xyz[i]
                key = (
                    sha(f"control/{tic}".encode())
                    if control
                    else refs[idx[i, 0]]["key"]
                )
                if (
                    tic not in names
                    or key in used_keys
                    or tic in used_tics
                    or tic in excluded
                ):
                    continue
                if (
                    stars.query(v)[0] * ARCSEC < 360
                    or fields.query(v)[0] * ARCSEC < 1440
                    or (seen and np.max(np.asarray(seen) @ v) > np.cos(np.radians(0.1)))
                ):
                    continue
                seen.append(v)
                used_keys.add(key)
                used_tics.add(tic)
                rows.append([key, control, s, f"{tic:016d}", names[tic]])
                count["control" if control else "spectra"] += 1
                taken += 1
                if taken == limit:
                    break
    return dict(
        rows=rows,
        counts=count,
        lists=lists,
        prior=digest(work / "prior.json"),
        roster=digest(work / "roster.json"),
    )


def fetch(work):
    lock = load(HERE / "lock.json")
    require(digest(work / "plan.json") == lock["plan"], "changed selection")
    rows = load(work / "plan.json")["rows"]
    (work / "fits").mkdir(exist_ok=True)
    require(not (work / "receipts.json").exists(), "collection closed")
    with ThreadPoolExecutor(max_workers=4) as pool:
        hashes = list(pool.map(retrieve, ((work, r[2:]) for r in rows)))
    write(work / "receipts.json", hashes)
    print(len(rows), "requests,", hashes.count(None), "unavailable")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("work", type=Path)
    p.add_argument("stage", choices=["catalogs", "plan", "fetch"])
    a = p.parse_args()
    if a.stage == "plan":
        result = plan(a.work)
        write(a.work / "plan.json", result)
        print(result["counts"], digest(a.work / "plan.json"))
    elif a.stage == "catalogs":
        catalogs(a.work)
    else:
        fetch(a.work)
