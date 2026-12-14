"""Private read-only projections. Calibration and test visits have no object view."""

import json
import zlib
import time
import hashlib
import tempfile
import zipfile
from contextlib import closing
from collections import defaultdict

import reservoir as store
from colour_objects import timeline
from common import HERE, DATA, utc, sha, fb
from archive_view import cpu_requirements, load, allowed, visible, open_fields
from research_kit import archive

OPEN = "role in ('fit','explore') and records is not null"


def read():
    db = store.read(store.path("colours"))
    db.execute("begin")
    return db


def methods():
    # Explicit allowlist. This kit is usable without a station or study data.
    names = (
        "colour_benchmark.py",
        "colour_model.py",
        "colour_objects.py",
        "wavelengths.py",
        "COLOURS.md",
    )
    files = {name: (HERE / name).read_bytes() for name in names}
    files["requirements.txt"] = cpu_requirements(HERE)
    return archive(files)


def summary():
    status = json.loads((store.HOME / "colours.json").read_text())
    status["stale"] = time.time() - (store.HOME / "colours.json").stat().st_mtime > 180
    if "counts" not in status:
        return status
    totals = defaultdict(int)
    channels = defaultdict(lambda: [0, 0, 0])
    options = []
    with closing(read()) as db:
        for field, ranking in db.execute(
            "select info,ranking from visits where " + OPEN + " order by id desc"
        ):
            meta = json.loads(field)
            rank = load(ranking)
            totals["fields"] += 1
            for k in ("objects", "linked", "rejected"):
                totals[k] += meta[k]
            totals["flagged"] += len(rank["results"])
            for k, x in rank["stats"].items():
                for j, n in enumerate(x):
                    channels[k][j] += n
            for row in rank["results"]:
                options.append(dict(row, field=meta["id"]))
    # Show every channel that has flags. A large catalogue cannot crowd out another.
    top = []
    slots = defaultdict(int)
    known = set()
    for item in sorted(options, key=lambda s: -s["reasons"][0]["score"]):
        ch = item["reasons"][0]["channel"]
        if slots[ch] < 3 and item["key"] not in known:
            top.append(item)
            slots[ch] += 1
            known.add(item["key"])
    return dict(status, totals=totals, channels=channels, examples=top)


def neighbours(db, obj):
    # Retain direct position coincidences for inspection even when a conflicting
    # or ambiguous connection keeps them out of the scored group.
    row = db.execute("select pairs from fields where id=?", (obj["field"],)).fetchone()
    if not row or not row[0]:
        return []
    anchor = obj["key"].partition(":")[0]
    index = obj["members"][anchor]["index"]
    result = []
    for g in load(row[0]):
        if anchor not in (g["left"], g["right"]):
            continue
        left = anchor == g["left"]
        other = g["right" if left else "left"]
        for hit in g["pairs"]:
            j = hit["b" if left else "a"]
            if (
                hit["a" if left else "b"] != index
                or obj["members"].get(other, {}).get("index") == j
            ):
                continue
            data = db.execute(
                "select products from products where field=? and source=?",
                (obj["field"], other),
            ).fetchone()
            if data:
                record = load(data[0])["rows"][j]
                reason = (
                    "row limit"
                    if g["capped"]
                    else "ambiguous"
                    if hit["ambiguous"]
                    else "no reliable association"
                    if hit.get("posterior", 0) < 0.99
                    else "inconsistent links"
                )
                result.append(
                    dict(
                        source=other,
                        id=record["id"],
                        reason=reason,
                        arcsec=hit["arcsec"],
                    )
                )
    return result


def lookup(key):
    key = key.strip()
    if not 2 <= len(key) <= 180:
        raise ValueError("Invalid identifier")
    records = []
    histories = {}
    access = visible()
    with closing(read()) as db:
        # A bare ID may occur in different catalogues. Keep their histories
        # distinct and never walk a transitive chain of aliases.
        names = (
            [key]
            if ":" in key
            else [
                name
                for (name,) in db.execute(
                    "select distinct name from aliases where substr(name,instr(name,':')+1)=?",
                    (key,),
                )
            ]
        )
        for name in names:
            samples = []
            for i, blob in db.execute(
                """select h.field,h.events from aliases a join history h on a.event=h.id
                 join visits v on h.field=v.id where a.name=? and v.role in ('fit','explore') order by h.id""",
                (name,),
            ):
                samples.extend(dict(event, field=i) for event in load(blob))
            if samples:
                histories[name] = timeline(samples)
        for i, info, blob, rank in db.execute(
            "select id,info,records,ranking from visits where "
            + OPEN
            + " order by id desc"
        ):
            raw = zlib.decompress(blob)
            value = key.partition(":")[2] if ":" in key else key
            if json.dumps(value).encode() not in raw:
                continue
            for index, obj in enumerate(json.loads(raw)):
                names = {k + ":" + v["id"] for k, v in obj["members"].items()}
                if key not in names and not any(
                    key == v["id"] for v in obj["members"].values()
                ):
                    continue
                ranking = load(rank)
                reasons = next(
                    (x["reasons"] for x in ranking["results"] if x["index"] == index),
                    [],
                )
                meta = json.loads(info)
                records.append(
                    dict(
                        obj,
                        field=i,
                        index=index,
                        tag=meta["tag"],
                        received=utc(meta["closed"]),
                        reasons=reasons,
                        can_replay=all(
                            db.execute(
                                "select 1 from visits where id=? and " + OPEN, (j,)
                            ).fetchone()
                            for j in ranking["bank"]
                        ),
                    )
                )
    with closing(open_fields()) as sky:
        sky.execute("begin")
        for record in records:
            row = sky.execute(
                "select id,tag,started,closed,version from fields where id=? and pairs is not null",
                (record["field"],),
            ).fetchone()
            record["raw"] = bool(row and allowed(row, access))
            record["nearby"] = neighbours(sky, record) if record["raw"] else []
    return dict(query=key, visits=records, histories=histories)


def study_zip(db, files):
    # Stream one original at a time. Never build the entire study in RAM.
    out = tempfile.TemporaryFile()
    try:
        hashes = []
        with zipfile.ZipFile(
            out, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1
        ) as kit:
            for name, data in files.items():
                kit.writestr(name, data)
                hashes.append(f"{hashlib.sha256(data).hexdigest()}  {name}\n")
            for info, raw in db.execute(
                "select info,original from visits where original is not null order by id"
            ):
                h = json.loads(info)["hash"]
                data = zlib.decompress(raw)
                if hashlib.sha256(data).hexdigest() != h:
                    raise ValueError("Changed field")
                kit.writestr("fits/" + h, data)
                hashes.append(f"{h}  fits/{h}\n")
            kit.writestr("SHA256SUMS", "".join(hashes))
        out.seek(0)
        return out
    except BaseException:
        out.close()
        raise


def package(field=None, index=None):
    with closing(read()) as db:
        doc = json.loads(db.execute("select doc from protocol").fetchone()[0])
        folder = DATA / "versions" / doc["version"]
        names = [
            "colour_objects.py",
            "colour_model.py",
            "colour_survey.py",
            "science.lock",
        ]
        if fb.identity({name: sha(folder / name) for name in names}) != doc["version"]:
            raise ValueError("Unverified reader")
        files = {k: (folder / k).read_bytes() for k in names}
        files["requirements.txt"] = cpu_requirements(folder)
        if field is None:
            result = db.execute("select result from final where id=1").fetchone()
            if not result:
                raise FileNotFoundError()
            receipt = dict(doc, **json.loads(result[0]))
            files["study.json"] = json.dumps(receipt, allow_nan=False).encode()
            return study_zip(db, files)
        else:
            row = db.execute(
                "select records,ranking,info from visits where id=? and " + OPEN,
                (field,),
            ).fetchone()
            if not row:
                raise FileNotFoundError()
            entries = load(row[0])
            if not 0 <= index < len(entries):
                raise ValueError("Invalid record")
            ranking = load(row[1])
            expected = next(
                (x["reasons"] for x in ranking["results"] if x["index"] == index), []
            )
            packet = dict(
                field=json.loads(row[2]),
                index=index,
                version=doc["version"],
                target=entries[index],
                expected=expected,
                bank=ranking["bank"],
            )
            files["record.json"] = json.dumps(packet, allow_nan=False).encode()
            files["replay_object.py"] = (HERE / "replay_object.py").read_bytes()
            for i in ranking["bank"]:
                item = db.execute(
                    "select records from visits where id=? and " + OPEN, (i,)
                ).fetchone()
                if not item:
                    raise FileNotFoundError()
                files[f"peers/{i}.json"] = zlib.decompress(item[0])
    return archive(files)
