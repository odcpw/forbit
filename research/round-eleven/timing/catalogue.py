"""Post-disclosure diagnostic. Does a later-sector period match a catalogued signal?"""

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import study as s


def labels(work):
    s.private(work)
    cats = work.parents[1] / "reserve10/catalogs"
    pool = s.load(work / "pool.json")
    periods = defaultdict(list)
    for name, key, field in [("eb", "tess_id", "period"), ("toi", "tid", "pl_orbper")]:
        path = cats / f"{name}.csv"
        s.require(s.sha(path.read_bytes()) == pool["inputs"][name], "catalogue drift")
        with path.open() as stream:
            for r in csv.DictReader(stream):
                if name == "eb":
                    group = "EB"
                elif r["tfopwg_disp"] in ("KP", "CP"):
                    group = "KP_CP"
                elif r["tfopwg_disp"] == "PC":
                    group = "PC"
                else:
                    continue
                if float(r[field] or 0) > 0:
                    periods[group, int(r[key])].append(float(r[field]))
    refs = s.load(work / "references.json")
    s.require(
        s.digest(refs) == s.load(HERE / "result.json")["references"]
        and s.sha((work / "roster.json").read_bytes())
        == s.load(HERE / "seal.json")["roster"],
        "changed timing inputs",
    )
    result = []
    for (row, _, _), (_, ref) in zip(s.roster(work), refs, strict=True):
        if ref is None:
            result.append(None)
            continue
        known = periods[row[0], int(row[2])]
        direct = any(abs(ref[0] / q - 1) <= 0.01 for q in known)
        alias = any(abs(ref[0] / (k * q) - 1) <= 0.01 for q in known for k in (0.5, 2))
        result.append("direct" if direct else "alias" if alias else "other")
    return result


def counts():
    s.check()
    rows = s.load(HERE / "events.json")
    flags = s.load(HERE / "catalogue.json")
    totals = defaultdict(Counter)
    for row, label in zip(rows, flags, strict=True):
        s.require((label is None) == (row["reference"] != "measured"), "availability")
        if label is None:
            continue
        s.require(label in {"direct", "alias", "other"}, "unknown agreement")
        for name in (row["group"], "all"):
            totals[name][label] += 1
            if label == "direct":
                for k in ("box", "refit"):
                    totals[name][k] += int(
                        k in row and row[k][0] <= 0.01 and row[k][1] <= 5
                    )
    for name, val in totals.items():
        print(name, dict(val))


if __name__ == "__main__":
    if len(sys.argv) == 2:
        s.require(
            labels(Path(sys.argv[1]).resolve()) == s.load(HERE / "catalogue.json"),
            "changed period matches",
        )
    counts()
