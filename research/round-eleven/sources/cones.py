"""Public VizieR and SIMBAD data, private cached responses, no empty-on-error fallback."""

import csv
import io
import sys
import time
from datetime import UTC, datetime
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

sys.path.insert(0, str(Path(__file__).resolve().parent))
from collect import HERE, load, require, sha, write

CATS = "I/355/gaiadr3,B/vsx/vsx,II/366/catv2021,J/ApJS/268/4,J/ApJS/279/50,I/358/veb,I/358/vclassre,J/A+A/691/A242,B/gcvs/gcvs_cat,I/358/vrotmod,J/ApJS/258/16/tess-ebs"


def requests(r):
    x, y = r["ra"], r["dec"]
    point = f"POINT('ICRS',{x:.9f},{y:.9f})"
    near = f"1=CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{x:.9f},{y:.9f},"

    def query(adql):
        return "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?" + urlencode(
            {"request": "doQuery", "lang": "adql", "format": "csv", "query": adql}
        )

    yield (
        "viz",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
        + urlencode(
            {
                "-source": CATS,
                "-c": f"{x:.9f} {y:+.9f}",
                "-c.rs": "126",
                "-out.max": "10000",
                "-out.add": "_r,_RAJ,_DEJ",
                "-sort": "_r",
            }
        ),
    )
    yield (
        "sim",
        query(
            f"SELECT TOP 300 b.main_id,b.ra,b.dec,b.otype,b.sp_type,b.nbref,3600*DISTANCE(POINT('ICRS',b.ra,b.dec),{point}) as sep FROM basic AS b WHERE {near}0.035)) ORDER BY sep"
        ),
    )
    yield (
        "refs",
        query(
            f"SELECT TOP 2000 b.main_id,r.bibcode,r.title FROM basic AS b JOIN has_ref AS h ON b.oid=h.oidref JOIN ref AS r ON r.oidbib=h.oidbibref WHERE {near}0.002777778))"
        ),
    )


def tables(text):
    result = {}
    for part in text.split("#Table\t")[1:]:
        name = part.split("#Name: ")[1].splitlines()[0]
        lines = [
            x for x in part.splitlines()[1:] if x.strip() and not x.startswith("#")
        ]
        rows = []
        if lines:
            hdr, units, rule, *data = lines
            require(
                hdr.startswith("_r\t")
                and rule.startswith("-")
                and units.startswith("arcsec"),
                "unexpected format",
            )
            for row in data:
                vals = [x.strip() for x in row.split("\t")]
                rows.append(dict(zip(hdr.split("\t"), vals, strict=True)))
        require(name not in result and len(rows) < 10000, "duplicate or truncated")
        result[name] = rows
    require(
        result.get("I/355/gaiadr3") and "#INFO\tError" not in text, "incomplete cone"
    )
    return result


def parse(key, data):
    text = data.decode("utf8")
    if key == "viz":
        return tables(text)
    items = csv.DictReader(io.StringIO(text))
    require(
        items.fieldnames
        and items.fieldnames[0] == "main_id"
        and ("bibcode" if key == "refs" else "sep") in items.fieldnames,
        "bad simbad query",
    )
    rows = list(items)
    require(len(rows) < (2000 if key == "refs" else 300), "truncated simbad")
    return rows


def cone(root, r, fetch=False):
    out = {}
    for key, url in requests(r):
        name = r["code"] + "-" + key
        path = root / "cat" / name
        meta = path.with_suffix(".json")
        if fetch and not meta.exists():
            for attempt in range(3):
                try:
                    with urlopen(url, timeout=50) as reply:
                        data = reply.read()
                    parse(key, data)
                    path.write_bytes(data)
                    write(
                        meta,
                        {
                            "url": url,
                            "sha256": sha(data),
                            "utc": datetime.now(UTC).isoformat(),
                        },
                    )
                    break
                except (OSError, ValueError) as exc:
                    print(name, str(exc)[:120], flush=True)
                    time.sleep(2**attempt)
        if not meta.exists() and fetch:
            continue
        receipt = load(meta)
        data = path.read_bytes()
        require(
            receipt["url"] == url and receipt["sha256"] == sha(data), "changed cone"
        )
        out[key] = parse(key, data)
    return out


if __name__ == "__main__":
    root = Path(sys.argv[1])
    require(not root.resolve().is_relative_to(HERE.parents[2]), "private root")
    (root / "cat").mkdir(exist_ok=True)
    for r in load(root / "targets.json"):
        out = cone(root, r, True)
        print(r["code"], [(k, len(v)) for k, v in out.items()], flush=True)
