"""Nominate only terminal, single-visit TESS packets for manual cold storage."""

from collections import Counter
from contextlib import closing
from functools import lru_cache
import hashlib
import json
import re
import sqlite3

from cutouts import LAB_URL, LIMIT, _regular, eligible

# lab.tess caches the initial sector for one day. Its normal cache path
# must never encounter a missing raw copy inside that validity period.
HOT = 86400
TERMINAL = {
    ("excluded", "Depth not recovered"),
    ("incomplete", "Insufficient clean cadences"),
    ("incomplete", "Under two sampled events"),
    ("incomplete", "Weak source"),
}


def _sha(blob):
    return hashlib.sha256(blob).hexdigest()


def _identity(doc):
    return _sha(json.dumps(doc, sort_keys=True, allow_nan=False).encode())


def _report(folder, key):
    if not re.fullmatch("[a-f0-9]{64}", key):
        raise ValueError("Invalid report digest")
    path = folder / (key + ".json")
    _regular(path, 16 * 1024**2)
    doc = json.loads(path.read_bytes())
    if _identity(doc) != key:
        raise ValueError("Changed report")
    return doc


def software(station, doc):
    files = doc["software"]
    folder = station / "versions" / _identity(files)
    if not {"lab.py", "transit_check.py"} <= files.keys() or folder.is_symlink():
        raise ValueError("Missing archived lab sources")
    for name, digest in files.items():
        if not re.fullmatch(r"[a-zA-Z0-9_-]+[.](py|json)", name):
            raise ValueError("Bad source name")
        path = folder / name
        _regular(path, LIMIT)
        if _sha(path.read_bytes()) != digest:
            raise ValueError("Changed archived lab source")
    return folder


def _pointer(root, item, cutoff):
    path = root / "urls" / _sha(item["url"].encode())
    entry = _regular(path, 65536)
    if entry.st_nlink != 1 or json.loads(path.read_bytes()) != item:
        raise ValueError("Changed pointer")
    return max(entry.st_ctime, entry.st_mtime) < cutoff


def _db(root):
    db = root / "station/index.db"
    return closing(
        sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True, timeout=5)
    )


def _current(db, target, digest, cutoff):
    return db.execute(
        """select state,summary from lab_result
        where lane='TESS' and target=? and digest=? and task is null
        and unixepoch(stamp) < ? and not exists
        (select 1 from lab_queue where lane='TESS' and target=?)""",
        (target, digest, cutoff, target),
    ).fetchone()


def inventory(root, cutoff):
    station = root / "station"
    items, claims, seen = {}, {}, Counter()
    invalid = 0
    verified = set()

    @lru_cache(maxsize=8)
    def tile(key):
        return _report(station / "tiles", key)

    with _db(root) as db:
        for target, digest in db.execute(
            "select target,digest from lab_result where lane='TESS'"
        ):
            try:
                doc = _report(station / "lab", digest)
                refs = doc["inputs"]
                seen.update(r["sha256"] for r in refs)
                disposition = _current(db, target, digest, cutoff)
                if disposition not in TERMINAL or len(refs) != 1:
                    continue
                item = refs[0]
                evidence = doc["evidence"]
                lead = evidence["lead"]
                original = tile(evidence["original"])
                sector = original["sector"]
                if not (
                    doc["program"] == "TESS"
                    and doc["target"] == target
                    and (doc["disposition"], doc["summary"]) == disposition
                    and doc["summary"] == evidence["cutout"]["status"]
                    and doc["review"]["transmission"] == "disabled"
                    and "Ineligible for submission" in doc["review"]["holds"]
                    and target
                    == f"S{sector} C{original['cam']}.{original['ccd']} #{lead['index']}"
                    and original["flux_sha256"] == evidence["training_sha256"]
                    and lead in original["result"]["leads"]
                    and eligible(item, LAB_URL)
                    and item["url"].endswith(
                        f"?ra={lead['ra']:.7f}&dec={lead['dec']:.7f}&x=9&y=9&units=px&sector={sector}"
                    )
                ):
                    raise ValueError("Unverified terminal TESS input")
                if not _pointer(root, item, cutoff):
                    continue
                version = _identity(doc["software"])
                if version not in verified:
                    software(station, doc)
                    verified.add(version)
                key = item["sha256"]
                items[key] = item
                claims[key] = target, digest
            except (
                OSError,
                ValueError,
                TypeError,
                KeyError,
                AttributeError,
                IndexError,
            ):
                invalid += 1

    def guard(item):
        target, digest = claims[item["sha256"]]
        with _db(root) as db:
            row = _current(db, target, digest, cutoff)
        doc = _report(station / "lab", digest)
        return (
            row in TERMINAL
            and (doc["disposition"], doc["summary"]) == row
            and doc["inputs"] == [item]
            and _pointer(root, item, cutoff)
        )

    return {k: v for k, v in items.items() if seen[k] == 1}, invalid, guard
