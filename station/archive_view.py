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


def visible():
    # The collector closes before the study assigns a role. Default deny,
    # including on rotation, pending assignment or a missing study ledger.
    if not store.path("colours").is_file():
        return {}
    with closing(store.read(store.path("colours"))) as ledger:
        return {
            i: json.loads(info)
            for i, info in ledger.execute(
                "select id,info from visits where role in ('reference','fit','explore')"
            )
        }


def allowed(row, access):
    meta = access.get(row["id"])
    return (
        meta
        and all(meta[k] == row[k] for k in ("tag", "started", "closed"))
        and meta["reader"] == row["version"]
    )


def recent():
    status = json.loads((store.HOME / "wavelengths.json").read_text())
    status["limit"] = store.LIMITS["wavelengths"]
    status["fields"] = []
    access = visible()
    for item in status["services"].values():
        if item.get("error") and not item["error"].startswith("HTTP "):
            item["error"] = "Archive unavailable"
    with closing(open_fields()) as c:
        c.execute("begin")
        for field in c.execute(
            """select * from fields where pairs is not null order by id desc"""
        ):
            if len(status["fields"]) == 12:
                break
            if not allowed(field, access):
                continue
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
    access = visible()
    if number not in access:
        raise FileNotFoundError()
    with closing(open_fields()) as c:
        c.execute("begin")
        row = c.execute(
            "select * from fields where id=? and pairs is not null", (number,)
        ).fetchone()
        if not row or not allowed(row, access):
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
