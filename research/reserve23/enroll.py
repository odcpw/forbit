"""Reserve unseen products using only pointing lists and private exposure metadata."""

import csv
import json
from pathlib import Path
import re
import sys

from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "forward"))
from enroll import xyz
from spoc import load, require, sha


def select(history, manifests, private):
    old = load(history / "prior.json")
    x = load(history / "exposure.json")
    fields = cKDTree(xyz(old["fields"]))
    pos = (
        old["sky"]
        + x["current"]
        + x["reserved"]
        + x["previous"]
        + load(history / "live.json")
    )
    active = load(private / "active.json")
    require(len(active) > 8000, "incomplete current station inventory")
    previous = load(HERE.parent / "forward/roster.json")["targets"]
    sky = cKDTree(xyz(pos + active + [[r["ra"], r["dec"]] for r in previous]))
    prior = set(map(int, old["tic"] + x["ids"])) | set(
        map(int, (history / "products").read_text().split())
    )
    prior.update(r["tic"] for r in previous)
    prior.update(map(int, (private / "seen.txt").read_text().split()))
    source = (history / "historical.csv").read_bytes()
    require(
        sha(source) == load(HERE.parent / "forward/roster.json")["catalog_sha256"],
        "changed PS metadata",
    )
    catalog = {}
    for r in csv.DictReader(source.decode().splitlines()):
        ref = re.search(
            r"adsabs.harvard.edu/abs/((?:19|20)\d\d[^/ ]*)/", r["pl_refname"]
        )
        if not ref or int(ref[1][:4]) > 2017 or not r["tic_id"]:
            continue
        tic = int(r["tic_id"].split()[-1])
        hours = float(r["pl_trandur"] or 0)
        p = float(r["pl_orbper"])
        a, d = float(r["ra"]), float(r["dec"])
        v = xyz([[a, d]])
        if (
            tic in prior
            or not 0.5 < hours < 7
            or p * 24 < 5.2 * hours
            or sky.query(v)[0][0] * 206265 < 360
            or fields.query(v)[0][0] * 206265 < 1440
        ):
            continue
        if tic in catalog:
            require(catalog[tic]["planet"] == r["pl_name"], "multiple planets")
        catalog[tic] = dict(
            tic=tic,
            planet=r["pl_name"],
            period=p,
            hours=hours,
            ref=ref[1],
            ra=a,
            dec=d,
            phase_count=min(8, int(p * 24 / (2.6 * hours))),
        )
    visits = {k: [] for k in catalog}
    raw = {}
    for s in range(1, 97):
        b = (manifests / "lists" / f"{s:03}.csv").read_bytes()
        raw[f"list{s}"] = sha(b)
        for line in b.splitlines():
            if line[:1].isdigit() and (k := int(line.split(b",", 1)[0])) in visits:
                visits[k].append(s)
    selected = []
    for k in sorted(visits, key=lambda k: sha(f"reserve23/{k}".encode())):
        ss = visits[k]
        if ss and ss[-1] - ss[0] >= 12:
            candidate = dict(catalog[k], sectors=[ss[0], ss[-1]], products=[])
            if any(
                (
                    (
                        xyz([[r["ra"], r["dec"]]])
                        - xyz([[candidate["ra"], candidate["dec"]]])
                    )
                    ** 2
                ).sum()
                < (360 / 206265) ** 2
                for r in selected
            ):
                continue
            selected.append(candidate)
            if len(selected) == 24:
                break
    require(selected, "empty roster")
    for s in sorted({n for r in selected for n in r["sectors"]}):
        b = (manifests / "products" / f"{s}.txt").read_bytes()
        raw[f"products{s}"] = sha(b)
        for row in selected:
            if s in row["sectors"]:
                pattern = rf"^curl -C - -L -o (tess\d{{13}}-s{s:04d}-{row['tic']:016d}-\d{{4}}-s_lc\.fits) "
                (name,) = re.findall(pattern.encode(), b, re.M)
                row["products"].append(name.decode())
    audit = [
        history / k for k in ["prior.json", "exposure.json", "products", "live.json"]
    ] + [
        private / "active.json",
        private / "seen.txt",
        HERE.parent / "forward/roster.json",
    ]
    return dict(
        catalog_sha256=sha(source),
        audit={p.name: sha(p.read_bytes()) for p in audit},
        manifests=sha(json.dumps(raw, sort_keys=True).encode()),
        targets=selected,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            select(*map(Path, sys.argv[1:])), sort_keys=True, indent=2, allow_nan=False
        )
    )
