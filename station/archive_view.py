"""Private read-only browse and export of the rolling multiwavelength cache."""

import hashlib
import json
import sqlite3
import zlib
from contextlib import closing

import reservoir as store
from common import HERE, DATA, fb, sha, utc
from research_kit import archive


def open_fields():
    c = store.read(store.path("wavelengths"))
    c.row_factory = sqlite3.Row
    return c


def load(blob):
    return json.loads(zlib.decompress(blob))


def recent():
    status = json.loads((store.HOME / "wavelengths.json").read_text())
    status["limit"] = store.LIMITS["wavelengths"]
    status["fields"] = []
    with closing(open_fields()) as c:
        c.execute("begin")
        for field in c.execute(
            """select id,kind,tag,closed,ra,dec,pairs from fields
               where pairs is not null order by id desc limit 12"""
        ):
            number = field["id"]
            counts = [
                dict(row)
                for row in c.execute(
                    """select source,total,usable,capped from products
                   where field=? and source!='target' order by source""",
                    (number,),
                )
            ]
            samples = []
            for source, product in c.execute(
                "select source,products from products where field=? and source like 'SPHEREx %'",
                (number,),
            ):
                record = load(product)
                samples.append(
                    dict(
                        source=source,
                        reason=record.get("reason"),
                        wavelength=record.get("wavelength_um"),
                        obs=record.get("obs"),
                        contrast=record["rows"][0]["data"]["mean_contrast_mjy_sr"]
                        if record["rows"]
                        else None,
                    )
                )
            groups = load(field["pairs"])
            comparisons = []
            for group in groups:
                hits = group.pop("pairs")
                group["ambiguous"] = sum(p["ambiguous"] for p in hits)
                if hits or group["left"] == "target" or any(group["shifted"]):
                    comparisons.append(group)
            status["fields"].append(
                dict(
                    id=number,
                    kind=field["kind"],
                    tag=field["tag"],
                    closed=utc(field["closed"]),
                    ra=field["ra"],
                    dec=field["dec"],
                    products=counts,
                    samples=samples,
                    matches=sum(g["count"] for g in groups),
                    comparisons=comparisons,
                )
            )
    return status


def package(number):
    files = {}
    with closing(open_fields()) as c:
        c.execute("begin")
        row = c.execute(
            "select * from fields where id=? and pairs is not null", (number,)
        ).fetchone()
        if not row:
            raise FileNotFoundError()
        field = dict(row)
        field["pairs"] = load(field["pairs"])
        field["products"] = {
            name: load(blob)
            for name, blob in c.execute(
                "select source,products from products where field=? order by source",
                (number,),
            )
        }
        responses = c.execute(
            "select source,url,stamp,hash,raw from downloads where field=? order by rowid",
            (number,),
        ).fetchall()
    field["receipts"] = []
    for source, url, stamp, digest, blob in responses:
        raw = zlib.decompress(blob)
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError("Archive response checksum failed")
        key = "responses/" + digest
        files[key] = raw
        field["receipts"].append(
            dict(source=source, url=url, stamp=stamp, sha256=digest, file=key)
        )
    version = field["version"]
    folder = DATA / "versions" / version
    root = folder if folder.is_dir() else HERE
    names = ("wavelengths.py", "deep_archive.py")
    if fb.identity({k: sha(root / k) for k in names}) != version:
        raise ValueError("Reader version unavailable")
    for name in names:
        files[name] = (root / name).read_bytes()
    files["field.json"] = json.dumps(field, allow_nan=False, indent=2).encode()
    files["replay_field.py"] = (HERE / "replay_field.py").read_bytes()
    files["requirements.txt"] = cpu_requirements(HERE)
    return archive(files)


def cpu_requirements(folder):
    # Field replay only needs the CPU libraries from the station environment.
    packages = {
        "astropy",
        "astropy-iers-data",
        "numpy",
        "packaging",
        "pyerfa",
        "pyyaml",
        "scipy",
    }
    return "".join(
        line
        for line in (folder / "science.lock").read_text().splitlines(keepends=True)
        if line.partition("==")[0] in packages
    ).encode()
