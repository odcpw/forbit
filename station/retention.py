"""Retire reproducible inputs under pressure, retaining exact replay receipts."""

import argparse
import base64
import collections
import fcntl
import hashlib
import json
import os
import re
import sqlite3
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
from urllib.request import Request, urlopen

import cutouts
from archive_space import GIB, archive_has_room, usage

ID = re.compile(r"[0-9a-f]{64}")
LIGHT = re.compile(
    r"https://archive\.stsci\.edu/hlsps/kbonus-bkg/lcs/\d{4}/(\d{9})/hlsp_kbonus-bkg_kepler_kepler_kic-\1_kepler_v1\.0_lc\.fits"
)
IMAGE = re.compile(
    r"https://irsa\.ipac\.caltech\.edu/ibe/data/ztf/products/sci/[0-9_/]+ztf_[a-z0-9_]+\.fits\?center=[0-9.-]+,[0-9.-]+&size=[0-9.]+"
)
START, TARGET = 88 * GIB, 81 * GIB
# TESScut regenerates timestamps and checksums. Keep both ends of the
# original ZIP including FITS headers and its central directory.
EDGE = 65536


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def checked(path):
    obj = json.loads(path.read_bytes())
    if digest(json.dumps(obj, sort_keys=True, allow_nan=False).encode()) != path.stem:
        raise ValueError(f"changed report {path.stem}")
    return obj


def verify(item, raw):
    if len(raw) != item["bytes"] or digest(raw) != item["sha256"]:
        raise ValueError("original bytes not reproduced")


def receipt(root, key):
    if not ID.fullmatch(key):
        raise ValueError("invalid identity")
    return root / "replay" / key


def lease(raw, item):
    """Mark a current FITS reader under the same lock used by retirement."""
    url = item.get("url", "")
    if not (LIGHT.fullmatch(url) or IMAGE.fullmatch(url)):
        return
    key = item["sha256"]
    if not ID.fullmatch(key):
        raise ValueError("invalid FITS digest")
    path = raw / key
    with cutouts._lock(raw):
        try:
            st = path.lstat()
        except FileNotFoundError:
            return
        if time.time() - st.st_ctime > 1800:
            os.utime(path, ns=(time.time_ns(), st.st_mtime_ns), follow_symlinks=False)


def restore(root, key):
    """Restore one retired input only on explicit demand, never accept drift."""
    from common import archive_budget

    p = receipt(root, key)
    if not p.is_file():
        return False
    rec = json.loads(p.read_bytes())
    item = rec["item"]
    url = item["url"]
    size = item["bytes"]
    if not 0 < size <= cutouts.LIMIT or item["sha256"] != key:
        raise ValueError("bad receipt")
    request = Request(url, headers={"User-Agent": "fOrbit/0.1 (research replay)"})
    if rec["kind"] == "control" and LIGHT.fullmatch(url):
        request.add_header("Range", f"bytes=0-{size - 1}")
        dest = root / "station/null-search" / (key + ".fits")
    elif rec["kind"] == "range" and LIGHT.fullmatch(url):
        if not ID.fullmatch(rec["screen"]):
            raise ValueError("bad screen")
        request.add_header("Range", f"bytes=0-{size - 1}")
        dest = root / "station/shortlist" / (rec["screen"] + ".fits")
    elif (rec["kind"] == "fits" and (LIGHT.fullmatch(url) or IMAGE.fullmatch(url))) or (
        rec["kind"] == "zip" and cutouts.eligible(item)
    ):
        dest = root / "raw" / key
    else:
        raise ValueError("unexpected product")
    if dest.exists():
        cutouts._regular(dest, size)
        verify(item, dest.read_bytes())
        return True
    if not archive_has_room(root):
        raise OSError("archive reserve")
    with archive_budget(url), urlopen(request, timeout=120) as reply:
        raw = reply.read(size if rec["kind"] in ("range", "control") else size + 1)
    if rec["kind"] == "zip" and digest(raw) != key and len(raw) == size:
        decoder = zlib.decompressobj()
        edges = decoder.decompress(
            base64.b64decode(rec["edges"], validate=True), 2 * EDGE + 1
        )
        if not decoder.eof or decoder.unused_data:
            raise ValueError("incomplete replay header")
        if len(edges) != 2 * EDGE:
            raise ValueError("invalid ZIP edges")
        raw = edges[:EDGE] + raw[EDGE:-EDGE] + edges[EDGE:]
    verify(item, raw)
    cutouts._install(dest, raw)
    verify(item, dest.read_bytes())
    return True


def plan(root, cutoff):
    s = root / "station"
    pinned = set()
    # Preserve one frozen validation sample. Do not consult changing selection queries.
    for file, sha in [
        ("stars", "cac0424dd343a0165190df4011d1ab4909b60f2889e68c10226783eb01c91a97"),
        ("sky", "58dd4d66ccf3518937efa5d3a7e56332dca465fc06be634820525549b0f43e80"),
    ]:
        path = s / "dec23" / (file + ".json")
        if path.exists():
            data = path.read_bytes()
            if digest(data) != sha:
                raise ValueError("validation inputs changed")
            if file == "stars":
                pinned.update(json.loads(data))
            else:
                for h, _ in json.loads(data):
                    job = checked(root / "runs" / (h + ".json"))
                    pinned.update(x["sha256"] for x in job["inputs"].values())
    candidates = {}
    with closing(
        sqlite3.connect((s / "index.db").as_uri() + "?mode=ro", uri=True, timeout=5)
    ) as db:
        db.execute("pragma query_only=on")
        latest = db.execute("select max(sector) from strips").fetchone()[0]
        keep = {
            r[0]
            for r in db.execute("""select substr(name,5) from records where source='kepler' and review
            union select kic from watchlist where reason in ('Signal for review','Reference','Focused by observer')
            union select key from jobs where lane='confirm' and finished is null
            union select kic from predictions""")
        }
        jobs = {
            r[0]
            for r in db.execute(
                "select key from jobs where lane in ('orbits','vet','gpu') and finished is null"
            )
        }
        for (h,) in db.execute("select digest from partial_stacks"):
            held = checked(s / (h + ".json"))
            pinned.update(row["sha256"] for row in held["inputs"].values())
        for (h,) in db.execute("select digest from lab_result where lane='Motion'"):
            held = checked(s / "lab" / (h + ".json"))
            pinned.update(row["sha256"] for row in held["inputs"])

        linked = {
            r[0]
            for r in db.execute(
                "select id from stacks where json_array_length(doc,'$.links')>0"
            )
        }
        for run, review in db.execute(
            "select id,review from records where source='ztf'"
        ):
            doc = checked(root / "runs" / (run + ".json"))
            protect = review or run in linked or any(run in job for job in jobs)
            for label, item in doc["inputs"].items():
                if label.startswith("image") and IMAGE.fullmatch(item["url"]):
                    if protect:
                        pinned.add(item["sha256"])
                    else:
                        candidates[item["sha256"]] = ("fits", item, None)
        for f in (s / "shortlist").glob("*.k1"):
            if not ID.fullmatch(f.stem):
                continue
            row = db.execute(
                """select s.doc,s.kic from screens s where s.id=? and not promoted and not audit
                and not exists(select 1 from diagnostics where screen=s.id)
                and not exists(select 1 from profiles where kic=s.kic and json_extract(payload,'$.extended') is not null)""",
                (f.stem,),
            ).fetchone()
            if not row or row[1] in keep:
                continue
            doc = json.loads(row[0])
            if (
                digest(json.dumps(doc, sort_keys=True, allow_nan=False).encode())
                != f.stem
            ):
                raise ValueError("changed screen")
            item = doc["inputs"]["curve"]
            if item.get("range") and LIGHT.fullmatch(item["url"]):
                candidates[item["sha256"]] = ("range", item, f.stem)
    for path in (s / "watch").glob("*.json"):
        doc = checked(path)
        protect = str(doc["info"]["kic"]) in keep
        # Keep every sector containing a reported dip, even on otherwise
        # quiet stars. A later quiet visit must not unpin an earlier event.
        events = {int(dip["sector"]) for dip in doc["result"].get("tess_dips", [])}
        for label, item in doc["inputs"].items():
            if not re.fullmatch("cut[0-9]{4}", label) or not cutouts.eligible(item):
                continue
            if (
                protect
                or not latest
                or int(label[3:]) >= latest - 1
                or int(label[3:]) in events
                or (
                    label in ("cut0014", "cut0015", "cut0026")
                    and doc["created"] < "2026-12-22T15:30:00"
                )
            ):
                pinned.add(item["sha256"])
            else:
                candidates[item["sha256"]] = ("zip", item, None)
    for ref in (root / "urls").iterdir():
        if not ID.fullmatch(ref.name):
            continue
        item = json.loads(ref.read_bytes())
        match = LIGHT.fullmatch(item["url"])
        if match and str(int(match[1])) not in keep:
            candidates[item["sha256"]] = ("fits", item, None)
    yield from controls(root, cutoff, pinned.union(candidates))
    for key, (kind, item, screen) in candidates.items():
        if key in pinned or not ID.fullmatch(key):
            continue
        if kind == "range":
            path = s / "shortlist" / (screen + ".k1")
        else:
            path = root / ("packed-tess" if kind == "zip" else "raw") / key
            if kind == "zip" and (root / "raw" / key).exists():
                continue
            pointer = root / "urls" / digest(item["url"].encode())
            if not pointer.is_file():
                continue
            current = json.loads(pointer.read_bytes())
            if any(current.get(k) != item[k] for k in ("url", "sha256", "bytes")):
                continue
        try:
            st = cutouts._regular(path, cutouts.LIMIT)
        except FileNotFoundError:
            continue
        if st.st_nlink == 1 and st.st_ctime < cutoff:
            yield st, path, dict(kind=kind, item=item, screen=screen)


def controls(root, cutoff, pinned):
    """Only completed control exposures, retaining results, clocks and all pending inputs."""
    from archive import kbonus

    folder = root / "station/null-search"
    version = folder / "status.json"
    if not version.is_file():
        return
    v = json.loads(version.read_bytes())["version"]
    if not ID.fullmatch(v):
        raise ValueError("bad study version")
    with closing(
        sqlite3.connect((folder / (v + ".sqlite")).as_uri() + "?mode=ro", uri=True)
    ) as c:
        completed = c.execute(
            "select kic,sha256,digest from runs where digest is not null"
        ).fetchall()
    for k, key, h in completed:
        if not ID.fullmatch(h) or not ID.fullmatch(key) or key in pinned:
            continue
        path = folder / (key + ".fits")
        if not path.is_file() or receipt(root, key).exists():
            continue
        st = cutouts._regular(path, 5100480)
        if st.st_nlink != 1 or st.st_ctime >= cutoff:
            continue
        doc = checked(folder / (h + ".json"))["result"]
        if str(doc["kic"]) != k or doc["input"] != key:
            raise ValueError("wrong control")
        item = {"sha256": key, "bytes": st.st_size, "url": kbonus(k)}
        yield st, path, dict(kind="control", item=item, screen=None)


def retire(entry):
    import stitched

    before, path, rec = entry
    key = rec["item"]["sha256"]
    root = path.parents[2] if rec["kind"] in ("range", "control") else path.parents[1]
    if rec["kind"] == "zip":
        raw = cutouts._inflate(path, rec["item"])
        if not raw.startswith(b"PK\x03\x04") or len(raw) <= 2 * EDGE:
            return 0
        rec["edges"] = base64.b64encode(
            zlib.compress(raw[:EDGE] + raw[-EDGE:])
        ).decode()
    elif rec["kind"] == "range":
        raw = stitched.decode(path.read_bytes())
    else:
        raw = path.read_bytes()
    verify(rec["item"], raw)
    p = receipt(root, key)
    encoded = json.dumps(rec, sort_keys=True).encode()
    if len(encoded) >= before.st_size:
        return 0
    if not p.exists():
        cutouts._install(p, encoded)
    other = json.loads(p.read_bytes())
    if any(other.get(k) != rec.get(k) for k in ("kind", "screen", "edges")) or any(
        other["item"].get(k) != rec["item"][k] for k in ("sha256", "url", "bytes")
    ):
        raise ValueError("receipt conflict")
    with cutouts._lock(path.parent):
        if rec["kind"] == "zip" and (root / "raw" / key).exists():
            return 0
        now = cutouts._regular(path, cutouts.LIMIT)
        if (
            now.st_nlink != 1
            or not os.path.samestat(now, before)
            or now.st_ctime_ns != before.st_ctime_ns
        ):
            return 0
        path.unlink()
    return before.st_size - p.stat().st_size


def run(root, apply, target, age, workers):
    if apply:
        (root / "replay").mkdir(exist_ok=True)
    for path in ("replay", "station/shortlist", "raw", "packed-tess", "urls"):
        if (root / path).is_symlink():
            raise ValueError("unexpected symlink")
    used = usage(root)
    if apply and used < START:
        print("Below pressure threshold")
        return
    entries = sorted(
        plan(root, time.time() - age),
        key=lambda e: (e[2]["kind"] == "zip", e[0].st_ctime),
    )
    totals = collections.Counter()
    for st, path, r in entries:
        totals[r["kind"]] += st.st_size
    print(json.dumps(dict(used=used, eligible=len(entries), bytes=totals)), flush=True)
    if not apply:
        return
    # Bound the work in flight and stop once the low-water mark is reached.
    saved = count = 0
    with ThreadPoolExecutor(workers) as pool:
        for i in range(0, len(entries), 64):
            for delta in pool.map(retire, entries[i : i + 64]):
                saved += delta
                count += int(delta > 0)
            if i % 1024 == 0:
                print(json.dumps(dict(retired=count, saved=saved)), flush=True)
            if used - saved <= target:
                break
    print(
        json.dumps(dict(retired=count, saved=saved, measured=usage(root, fresh=True))),
        flush=True,
    )


if __name__ == "__main__":
    from common import ROOT

    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--apply", action="store_true")
    options.add_argument("--restore", metavar="ORIGINAL_SHA256")
    args = parser.parse_args()
    with (ROOT / "station/.retention").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if args.restore:
            if not restore(ROOT, args.restore):
                raise SystemExit("no retirement receipt")
        else:
            run(ROOT, args.apply, TARGET, 3600, 5)
