"""Select fields from two published Gaia DR3 tables and private exposure exclusions."""

import csv
import json
import sys
import hashlib
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent


def sha(data):
    return hashlib.sha256(data).hexdigest()


def xyz(points):
    a, d = np.radians(points).T
    return np.column_stack([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])


def select(w):
    root = w / "where24-private"
    audit = {}

    def raw(label, path):
        b = path.read_bytes()
        audit[label] = sha(b)
        return b

    def doc(label, path):
        return json.loads(raw(label, path))

    def data(key):
        return list(
            csv.DictReader(raw(key, root / (key + ".csv")).decode().splitlines())
        )

    old = doc("prior", w / "bench05/prior.json")
    more = doc("exposure", w / "sixhours18/exposure.json")
    sky = (
        old["sky"]
        + more["previous"]
        + more["reserved"]
        + more["current"]
        + doc("active", root / "active.json")
        + doc("live", w / "forward19/live.json")
    )
    for name in ("forward", "reserve23", "coverage24"):
        d = doc(name, HERE.parent / name / "roster.json")
        sky.extend([[r["ra"], r["dec"]] for r in d.get("rows", d.get("targets"))])
    blocked = cKDTree(xyz(sky))
    fields = cKDTree(xyz(old["fields"]))

    def free(point):
        return (
            blocked.query(point)[0] * 206265 >= 360
            and fields.query(point)[0] * 206265 >= 1440
        )

    binaries = data("slice")
    refs = xyz([[float(r["ra"]), float(r["dec"])] for r in binaries])
    print("prior clearance", sum(free(x) for x in refs), file=sys.stderr)
    stars = data("stars")
    coords = xyz([[float(r["ra"]), float(r["dec"])] for r in stars])
    tree = cKDTree(coords)
    pairs = []
    for row, point in zip(binaries, refs, strict=True):
        if not free(point):
            continue
        k = row["source_id"]
        others = sorted(
            (np.linalg.norm(coords[i] - point) * 206265, i)
            for i in tree.query_ball_point(point, 65 / 206265)
            if stars[i]["source_id"] != k
        )
        pairs.append((row, others))
    centres = {}
    for s in range(1, 14):
        b = raw("list" + str(s), w / "bench05/lists" / f"{s:03}.csv")
        xy = np.array(
            [l.split(b",")[4:6] for l in b.splitlines() if l[:1].isdigit()], float
        )
        centres[s] = cKDTree(xyz(xy))

    def star(item):
        return dict(
            id=item["source_id"],
            g=float(item["phot_g_mean_mag"]),
            **{
                key: float(item[key]) if item[key] else None
                for key in ("ra", "dec", "pmra", "pmdec")
            },
        )

    order = sorted(pairs, key=lambda t: sha(("where24/" + t[0]["source_id"]).encode()))
    roster = []
    for row, v in order:
        a = star(row)
        if float(row["frequency_error"]) > 0.0001 or any(d < 6 for d, i in v):
            continue
        candidates = []
        for d, i in v:
            b = star(stars[i])
            if not (10 <= d <= 50 and abs(a["g"] - b["g"]) < 2.5 and free(coords[i])):
                continue
            if stars[i]["phot_variable_flag"] == "VARIABLE":
                continue
            if len(tree.query_ball_point(coords[i], 6 / 206265)) > 1:
                continue
            candidates.append((d, b))
        if not candidates:
            continue
        d, b = candidates[0]
        mid = [(a[k] + b[k]) / 2 for k in ("ra", "dec")]
        q = xyz([mid])[0]
        visits = [s for s, t in centres.items() if t.query(q)[0] * 57.296 < 0.4]
        pairs2 = [
            (abs(4 - (j - i)), i, j) for i in visits for j in visits if 3 <= j - i <= 5
        ]
        if not pairs2:
            continue
        _, s1, s2 = min(pairs2)
        roster.append(
            dict(
                source=a,
                other=b,
                mid=mid,
                arcsec=float(d),
                visits=[s1, s2],
                frequency=float(row["frequency"]),
            )
        )
    print(
        "pairs",
        Counter(
            "bright" if x["source"]["g"] < x["other"]["g"] else "faint" for x in roster
        ),
        file=sys.stderr,
    )
    return dict(rows=roster, audit=audit)


def encode(data):
    return (json.dumps(data, sort_keys=True, indent=1, allow_nan=False) + "\n").encode()


def separate(selection):
    cases = []
    key = []
    for row in selection["rows"]:
        pair = sorted([row["source"], row["other"]], key=lambda star: star["ra"])
        case = sha(encode(row["mid"]))[:12]
        cases.append(
            dict(
                field=case,
                mid=row["mid"],
                sectors=row["visits"],
                frequency=row["frequency"],
                coords=[
                    {n: a[n] for n in ("ra", "dec", "pmra", "pmdec")} for a in pair
                ],
            )
        )
        key.append(
            dict(
                field=case,
                source=pair.index(row["source"]),
                ids=[a["id"] for a in pair],
                magnitude=[a["g"] for a in pair],
                separation=round(row["arcsec"], 4),
            )
        )
    key = sorted(key, key=lambda r: r["field"])
    return dict(
        cases=sorted(cases, key=lambda r: r["field"]),
        key_sha256=sha(encode(key)),
        inputs=selection["audit"],
    ), key


if __name__ == "__main__":
    workspace = Path(sys.argv[1])
    fields, truth = separate(select(workspace))
    with (workspace / "where24-private/key.json").open("xb") as f:
        f.write(encode(truth))
    with (HERE / "fields.json").open("xb") as f:
        f.write(encode(fields))
