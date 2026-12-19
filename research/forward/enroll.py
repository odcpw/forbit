"""Construct a historical panel from catalogues and pointing lists, without flux."""

import csv
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "round-eight/transfer"))
from spoc import load, sha, require


def xyz(arr):
    a, d = np.radians(arr).T
    return np.column_stack([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])


def enroll(inputs, manifests):
    # Sky and TIC exclusions are private station history. The selected rows
    # themselves are all from public sources and are published for replay.
    old = load(inputs / "prior.json")
    extra = load(inputs / "exposure.json")
    positions = old["sky"] + extra["previous"] + extra["reserved"] + extra["current"]
    positions += load(inputs / "live.json")
    veto = set(old["tic"]) | set(map(int, extra["ids"]))
    veto.update(map(int, (inputs / "products").read_text().split()))
    fields = cKDTree(xyz(old["fields"]))
    sky = cKDTree(xyz(positions))
    catalog = {}
    source = (inputs / "historical.csv").read_bytes()
    for row in csv.DictReader(source.decode().splitlines()):
        ref = re.search(
            r"adsabs.harvard.edu/abs/((?:19|20)\d\d[^/ ]*)/", row["pl_refname"]
        )
        if not ref or int(ref[1][:4]) > 2017 or not row["tic_id"]:
            continue
        key = int(row["tic_id"].split()[-1])
        if not 0.5 < float(row["pl_trandur"] or 0) < 7:
            continue
        v = xyz([[float(row["ra"]), float(row["dec"])]])
        if (
            key in veto
            or sky.query(v)[0][0] * 206265 < 360
            or fields.query(v)[0][0] * 206265 < 1440
        ):
            continue
        candidate = dict(
            tic=key,
            planet=row["pl_name"],
            period=float(row["pl_orbper"]),
            hours=float(row["pl_trandur"]),
            ref=ref[1],
            date=row["pl_pubdate"],
            ra=float(row["ra"]),
            dec=float(row["dec"]),
        )
        if key in catalog:
            require(candidate["planet"] == catalog[key]["planet"], "multiple systems")
        catalog[key] = candidate
    visits = {k: [] for k in catalog}
    for sector in range(1, 97):
        with (manifests / "lists" / f"{sector:03}.csv").open() as f:
            for row in csv.DictReader(l for l in f if not l.startswith("#")):
                key = int(row["TICID"])
                if key in catalog:
                    visits[key].append(sector)
    selected = []
    for key, ss in sorted(visits.items()):
        if not ss or ss[-1] - ss[0] < 28:
            continue
        between = [n for n in ss if ss[0] + 12 <= n <= ss[-1] - 12]
        if between:
            selected.append(
                dict(catalog[key], sectors=[ss[0], between[0], ss[-1]], products=[])
            )
    vectors = xyz([[r["ra"], r["dec"]] for r in selected])
    require(not cKDTree(vectors).query_pairs(360 / 206265), "adjacent hosts")
    for s in sorted({n for r in selected for n in r["sectors"]}):
        raw = (manifests / "products" / f"{s}.txt").read_bytes()
        for r in selected:
            if s in r["sectors"]:
                pattern = rf"^curl -C - -L -o (tess\d{{13}}-s{s:04d}-{r['tic']:016d}-\d{{4}}-s_lc\.fits) "
                (name,) = re.findall(pattern.encode(), raw, re.M)
                r["products"].append(name.decode())
    return dict(catalog_sha256=sha(source), targets=selected)


if __name__ == "__main__":
    print(json.dumps(enroll(*map(Path, sys.argv[1:])), sort_keys=True, indent=2))
