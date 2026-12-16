"""Audit the archival crossmatch and recount the two later-visit checks."""

import argparse
import csv
import math
import re
import sys
from pathlib import Path
from statistics import median
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fourth
import secondary
from collect import filehash, load, prior, require, sha, write
from cones import cone

AUX = {
    "ogle": "https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/ecl.dat",
    "unknown.csv": "https://zenodo.org/records/15466293/files/exominerplusplus_catalog_unk_tces_s1-s67_tess-spoc-2min_complete_1-16-2025_1014.csv",
    "ctoi.csv": "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv",
}
MAST = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"


def acquire(path, url, fetch):
    if not path.exists() and fetch:
        path.parent.mkdir(exist_ok=True)
        with urlopen(url, timeout=100) as resp:
            data = resp.read(80_000_001)
            require(
                0 < len(data) <= 80_000_000 and b"<html" not in data[:400].lower(),
                "invalid catalogue",
            )
        tmp = path.with_suffix(".partial")
        tmp.write_bytes(data)
        tmp.replace(path)
    return filehash(path)


def links(folder, roster):
    # Use only the previously archived multi-sector indexes, never the files as shell commands.
    ids = {r["tic"]: r["code"] for r in roster}
    products = {}
    lists = sorted(folder.glob("m*-*.txt"))
    require(len(lists) == 19, "partial bulk index")
    for path in lists:
        for z in re.finditer(
            rb"-o (tess\d+-s\d+-s(\d+)-(\d+)-\d+_dvr\.xml) ", path.read_bytes()
        ):
            if int(z[3]) in ids:
                code = ids[int(z[3])]
                products[code] = max(
                    products.get(code, (0, "")), (int(z[2]), z[1].decode())
                )
    return {k: v[1] for k, v in products.items()}, prior.digest(
        [filehash(p) for p in lists]
    )


def dv(path, r):
    rows = []
    p, h, _ = r["clock"]
    for x in secondary.report(path, r):
        candidate = x.find("{*}planetCandidate")
        q = float(candidate.get("orbitalPeriodInDays"))
        t = float(candidate.get("epochTjd"))
        center = x.find(
            "{*}centroidResults/{*}differenceImageMotionResults/{*}msTicCentroidOffsets/{*}meanSkyOffset"
        )
        rows.append(
            {
                "number": int(x.get("planetNumber")),
                "period_ratio": round(p / q, 6),
                "offset_hours": round(math.remainder(h - t, q) * 24, 3),
                "arcsec": round(float(center.get("value")), 2)
                if center is not None
                else None,
            }
        )
    return rows


def catalogue(r, results, ogle):
    # Report all near commensurabilities in the declared period columns.
    # A ratio is an investigative clue only, especially after inspecting the spectrum.
    periods = []
    for obj in results["sim"]:
        name = "-".join(obj["main_id"].split())
        if name in ogle:
            periods.append(("OGLE", float(obj["sep"]), ogle[name]))
    for cat, cols in [
        ("J/ApJS/268/4/table1", ["Pvar"]),
        ("J/ApJS/268/4/table2", ["P1", "P2"]),
        ("B/vsx/vsx", ["Period"]),
        ("II/366/catv2021", ["Per"]),
        ("I/358/veb", ["Freq"]),
        ("J/ApJS/258/16/tess-ebs", ["Per"]),
    ]:
        for x in results["viz"][cat]:
            for col in cols:
                if x.get(col) and float(x[col]) > 0:
                    q = float(x[col])
                    periods.append((cat, float(x["_r"]), 1 / q if col == "Freq" else q))
    hits = []
    for cat, dist, q in periods:
        factor = r["clock"][0] / q
        closest = min([0.5, *range(1, 13)], key=lambda u: abs(factor / u - 1))
        if abs(factor / closest - 1) <= 0.002:
            hits.append([cat, round(dist, 2), round(factor, 6)])
    return hits


def archive(root, index, fetch):
    targets = load(root / "targets.json")
    require(
        sha((root / "targets.json").read_bytes())
        == load(HERE / "fourth-seal.json")["targets"],
        "different roster",
    )
    inputs = {key: acquire(root / "aux" / key, url, fetch) for key, url in AUX.items()}
    products, inputs["index"] = links(index, targets)
    inputs["catalogues"] = prior.digest(
        {p.name: filehash(p) for p in sorted((root / "cat").glob("*-*.json"))}
    )
    inputs["images"] = prior.digest(load(root / "pixels.json"))
    ctoi = [
        row["TIC ID"].strip()
        for row in csv.DictReader((root / "aux/ctoi.csv").open(encoding="utf-8-sig"))
    ]
    scores = list(csv.DictReader((root / "aux/unknown.csv").open()))
    ogle = {
        s[0]: float(s[3])
        for s in (l.split() for l in (root / "aux/ogle").read_text().splitlines())
        if s and s[3] != "-"
    }
    require(
        len(ctoi) == 5139 and len(scores) == 147567 and len(ogle) > 40000,
        "catalogue edition",
    )
    rows = {}
    for r in targets:
        code = r["code"]
        cats = cone(root, r)
        record = {
            "gaia_rows": len(cats["viz"]["I/355/gaiadr3"]),
            "sim_objects": len(cats["sim"]),
            "reference_links": len(cats["refs"]),
            "ctoi": ctoi.count(str(r["tic"])),
            "ratios": catalogue(r, cats, ogle),
            "dv": [],
        }
        if code in products:
            path = root / "dv" / products[code]
            inputs[code] = acquire(path, MAST + path.name, fetch)
            record["dv"] = dv(path, r)
            # External model score for the same run and first event only.
            tag = f"{r['tic']}-1-S{int(path.name.split('-')[1][1:])}-{int(path.name.split('-')[2][1:])}"
            match = [x for x in scores if x["TCE ID"] == tag]
            require(len(match) <= 1, "ambiguous score")
            if match:
                record["exo_score_first"] = float(match[0]["ExoMiner Score"])
        rows[code] = record
    return {"rows": rows, "receipts": inputs, "production_eligible": False}


def recount(evidence, images, visits, extra):
    expected = {"K", *(f"S{i:02}" for i in range(1, 11))}
    require(set(images) == set(visits) == set(evidence) == expected, "missing target")
    totals = {
        "images": 0,
        "gaia": 0,
        "links": 0,
        "ctoi": 0,
        "dv_targets": 0,
        "wave": 0,
        "dip": 0,
        "constant": 0,
        "offset": 0,
    }
    for code in sorted(expected):
        rows = images[code]
        require(
            len(rows) == 3 and all(r["events"] >= 3 and r["fit_ok"] for r in rows),
            "pixel coverage",
        )
        totals["images"] += len(rows)
        s = visits[code]["skill"]
        if code == "K":
            require(s["dip"] > max(s["wave"], 0), "comparison failed")
            continue
        cat = evidence[code]
        totals["gaia"] += cat["gaia_rows"]
        totals["links"] += cat["reference_links"]
        totals["ctoi"] += cat["ctoi"]
        totals["dv_targets"] += bool(cat["dv"])
        totals["offset"] += all(x["target_arcsec"] > 10 for x in rows)
        winner = max({"constant": 0, **s}.items(), key=lambda a: a[1])[0]
        totals[winner] += 1
        print(code, winner, "median offset", median(r["target_arcsec"] for r in rows))
    require(
        secondary.summarize(extra["rows"]) == extra["summary"]
        and len(extra["rows"]) == 8,
        "secondary mismatch",
    )
    return totals


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path)
    p.add_argument("--index", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--export", action="store_true")
    a = p.parse_args()
    if a.root:
        require(
            a.index and not a.root.resolve().is_relative_to(HERE.parents[2]),
            "private directory and indexes required",
        )
        fourth.run(a.root, None, None, "verify")
        secondary.run(a.root, "verify", None)
        ledger = archive(a.root, a.index, a.fetch)
        images = load(a.root / "locations.json")
        if a.export:
            write(HERE / "evidence.json", ledger)
            write(HERE / "locations.json", images)
        require(
            ledger == load(HERE / "evidence.json")
            and images == load(HERE / "locations.json"),
            "archive changed",
        )
    for name in ("fourth", "secondary"):
        seal = load(HERE / (name + "-seal.json"))
        require(
            all(filehash(HERE / k) == v for k, v in seal["code"].items()),
            "source drift",
        )
    print(
        recount(
            load(HERE / "evidence.json")["rows"],
            load(HERE / "locations.json"),
            load(HERE / "fourth.json")["visits"],
            load(HERE / "secondary.json"),
        )
    )


if __name__ == "__main__":
    main()
