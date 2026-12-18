"""Reversible byte shuffle for the retained two-HDU Kepler screen inputs."""

import argparse
import fcntl
import hashlib
import json
import os
import re
import shutil
import sqlite3
import time
import zlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from archive_space import FREE_FLOOR, GIB
from cutouts import _directory, _install, _regular

# KBONUS-BKG uses 76-byte records. Shuffle all bytes, including headers,
# without parsing the FITS, changing floating point values or dropping padding.
WIDTH = 76
MAXIMUM = 5_100_480
MAGIC = b"fOrbit-K1"


def encode(data):
    n = len(data) // WIDTH * WIDTH
    shuffled = np.frombuffer(data, "u1", n).reshape(-1, WIDTH).T.tobytes()
    return MAGIC + hashlib.sha256(data).digest() + zlib.compress(shuffled + data[n:], 1)


def decode(blob):
    if not blob.startswith(MAGIC):
        raise ValueError("unknown Kepler packing")
    header = len(MAGIC) + 32
    decoder = zlib.decompressobj()
    shuffled = decoder.decompress(blob[header:], MAXIMUM + 1)
    if not decoder.eof or decoder.unused_data or not 0 < len(shuffled) <= MAXIMUM:
        raise ValueError("incomplete or oversized Kepler input")
    n = len(shuffled) // WIDTH * WIDTH
    data = (
        np.frombuffer(shuffled, "u1", n).reshape(WIDTH, -1).T.tobytes() + shuffled[n:]
    )
    if hashlib.sha256(data).digest() != blob[len(MAGIC) : header]:
        raise ValueError("changed Kepler input")
    return data


def available(path):
    return path.is_file() or path.with_suffix(".k1").is_file()


def read(path):
    try:
        return path.read_bytes()
    except FileNotFoundError:
        cold = path.with_suffix(".k1")
        _regular(cold, MAXIMUM)
        return decode(cold.read_bytes())


def pack(path, digest, cutoff):
    before = _regular(path, MAXIMUM)
    if before.st_ctime >= cutoff or before.st_nlink != 1:
        return 0
    data = path.read_bytes()
    if not data or hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("screen digest mismatch")
    cold = path.with_suffix(".k1")
    if not cold.exists():
        blob = encode(data)
        if len(blob) >= len(data):
            return 0
        _install(cold, blob)
    verified = _regular(cold, MAXIMUM)
    if decode(cold.read_bytes()) != data:
        raise ValueError("Kepler round trip failed")
    if (
        _regular(cold, MAXIMUM).st_ctime_ns != verified.st_ctime_ns
        or _regular(path, MAXIMUM).st_ctime_ns != before.st_ctime_ns
    ):
        return 0
    path.unlink()
    with _directory(path.parent) as fd:
        os.fsync(fd)
    return len(data) - verified.st_size


def eligible(root, cutoff):
    # Leave all current and potential resampling inputs as ordinary FITS,
    # including the long-period branch. No survey DB locks during compression.
    files = {}
    for path in (root / "station/shortlist").glob("*.fits"):
        if re.fullmatch("[0-9a-f]{64}", path.stem):
            st = path.lstat()
            if st.st_nlink == 1 and st.st_ctime < cutoff:
                files[path.stem] = path
    db = sqlite3.connect(f"file:{root}/station/index.db?mode=ro", uri=True)
    try:
        for sid, path in files.items():
            row = db.execute(
                """select s.doc from screens s
                where s.id=? and (not s.promoted or s.audit)
                and not exists(select 1 from diagnostics where screen=s.id)
                and not exists(select 1 from profiles p where p.kic=s.kic
                    and json_extract(payload,'$.extended') is not null)
                and not exists(select 1 from jobs j where j.key=s.kic
                    and j.lane='confirm' and j.finished is null)""",
                (sid,),
            ).fetchone()
            if not row:
                continue
            doc = json.loads(row[0])
            if (
                hashlib.sha256(
                    json.dumps(doc, sort_keys=True, allow_nan=False).encode()
                ).hexdigest()
                != sid
            ):
                raise ValueError("invalid screen identity")
            yield path, doc["inputs"]["curve"]["sha256"]
    finally:
        db.close()


def rotate(root, apply, workers):
    cutoff = time.time() - 3600
    with (root / "station/shortlist/.pack").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        items = list(eligible(root, cutoff))
        print(
            json.dumps(
                {
                    "eligible": len(items),
                    "bytes": sum(p.stat().st_size for p, _ in items),
                }
            ),
            flush=True,
        )
        if not apply:
            return

        def process(item):
            if shutil.disk_usage(root).free < FREE_FLOOR + GIB:
                raise OSError("free space floor")
            return pack(*item, cutoff)

        saved = 0
        with ThreadPoolExecutor(workers) as pool:
            for i, delta in enumerate(pool.map(process, items), 1):
                saved += delta
                if i % 500 == 0 or i == len(items):
                    print(json.dumps({"processed": i, "saved": saved}), flush=True)


if __name__ == "__main__":
    from common import ROOT

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=2)
    args = parser.parse_args()
    rotate(ROOT, args.apply, args.workers)
