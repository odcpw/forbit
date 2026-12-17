"""Lossless cold storage for the archive watch's TESSCut ZIPs.

The digest always names the original ZIP. Only verified watch inputs can
be packed. A missing or damaged cold object is never a successful read.
"""

import fcntl
import hashlib
import json
import os
import re
import stat
import tempfile
import time
import zlib
from contextlib import contextmanager

LIMIT = 128 * 1024**2
HOT = 3600
URL = re.compile(
    r"https://mast\.stsci\.edu/tesscut/api/v0\.1/astrocut\?"
    r"ra=\d{1,3}\.\d{6}&dec=-?\d{1,2}\.\d{6}&x=9&y=9&units=px&sector=(\d+)"
)


def eligible(item):
    return (
        isinstance(item, dict)
        and isinstance(item.get("url"), str)
        and URL.fullmatch(item["url"]) is not None
        and isinstance(item.get("sha256"), str)
        and re.fullmatch("[0-9a-f]{64}", item["sha256"]) is not None
        and type(item.get("bytes")) is int
        and 0 < item["bytes"] <= LIMIT
    )


def _regular(path, maximum):
    s = path.lstat()
    if not stat.S_ISREG(s.st_mode) or s.st_size > maximum:
        raise ValueError("unsafe cutout path or size")
    return s


def _inflate(path, item):
    _regular(path, LIMIT)
    decoder = zlib.decompressobj()
    data = decoder.decompress(path.read_bytes(), item["bytes"] + 1)
    if (
        not decoder.eof
        or decoder.unused_data
        or len(data) != item["bytes"]
        or hashlib.sha256(data).hexdigest() != item["sha256"]
    ):
        raise ValueError("cold cutout failed original SHA-256 or length check")
    return data


@contextmanager
def _directory(path):
    fd = os.open(path, os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        yield fd
    finally:
        os.close(fd)


@contextmanager
def _lock(cold):
    # Serialize only handoff and hot leases. Compression occurs outside the lock.
    with _directory(cold) as fd:
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield


def _install(path, data):
    """Durably install a new file without overwriting an existing copy."""
    with tempfile.NamedTemporaryFile(dir=path.parent) as tmp:
        tmp.write(data)
        tmp.flush()
        os.fsync(tmp.fileno())
        try:
            os.link(tmp.name, path)
        except FileExistsError:
            pass
    with _directory(path.parent) as fd:
        os.fsync(fd)


def ensure(raw, item):
    """Materialize for ordinary path-based readers, retaining the cold master."""
    if not eligible(item):
        return
    cold = raw.parent / "packed-tess"
    cold.mkdir(mode=0o700, exist_ok=True)
    path = raw / item["sha256"]
    packed = cold / item["sha256"]
    with _lock(cold):
        if not path.exists():
            if not packed.exists():
                return
            _install(path, _inflate(packed, item))
        # Keep the archive mtime. A fresh ctime protects a reader against
        # rotation, including on mounts where access times are not updated.
        s = _regular(path, LIMIT)
        if time.time() - s.st_ctime > HOT / 2:
            os.utime(path, ns=(time.time_ns(), s.st_mtime_ns), follow_symlinks=False)


def pack(raw, item, cutoff):
    if not eligible(item):
        raise ValueError("not a watch cutout")
    cold = raw.parent / "packed-tess"
    path = raw / item["sha256"]
    packed = cold / item["sha256"]
    before = _regular(path, LIMIT)
    if before.st_ctime >= cutoff or before.st_nlink != 1:
        return 0
    data = path.read_bytes()
    if (
        len(data) != item["bytes"]
        or not data.startswith(b"PK\x03\x04")
        or hashlib.sha256(data).hexdigest() != item["sha256"]
    ):
        raise ValueError("raw cutout mismatch")
    existing = packed.exists()
    if not existing:
        encoded = zlib.compress(data, 1)
        if len(encoded) >= len(data):
            return 0
        _install(packed, encoded)
    # Verify from the installed object, never just the in-memory compressor.
    verified = _regular(packed, LIMIT)
    if _inflate(packed, item) != data:
        raise ValueError("cutout round trip failed")
    with _lock(cold):
        current = _regular(path, LIMIT)
        stored = _regular(packed, LIMIT)
        if (
            stored.st_ino != verified.st_ino
            or stored.st_ctime_ns != verified.st_ctime_ns
            or current.st_ino != before.st_ino
            or current.st_ctime_ns != before.st_ctime_ns
            or current.st_nlink != 1
            or current.st_size != len(data)
        ):
            return 0
        path.unlink()
    return len(data) - (0 if existing else packed.stat().st_size)


def inputs(root):
    """Only content-addressed watch reports can nominate cold files."""
    found = {}
    invalid = 0
    for report in (root / "station/watch").glob("*.json"):
        try:
            doc = json.loads(report.read_bytes())
            encoded = json.dumps(doc, sort_keys=True, allow_nan=False).encode()
            if hashlib.sha256(encoded).hexdigest() != report.stem:
                raise ValueError("changed watch report")
            for label, item in doc["inputs"].items():
                if (
                    re.fullmatch(r"cut\d{4}", label)
                    and eligible(item)
                    and int(URL.fullmatch(item["url"])[1]) == int(label[3:])
                ):
                    found[item["sha256"]] = item
        except (OSError, ValueError, TypeError, AttributeError, KeyError):
            invalid += 1
    return found, invalid


def rotate(root, apply, workers):
    import shutil
    from concurrent.futures import ThreadPoolExecutor

    from archive_space import FREE_FLOOR, GIB

    raw = root / "raw"
    cold = root / "packed-tess"
    items, invalid = inputs(root)
    cutoff = time.time() - HOT
    pending = []
    missing = 0
    for key, item in items.items():
        path = raw / key
        if not path.exists():
            missing += not (cold / key).is_file()
        elif path.lstat().st_ctime < cutoff:
            pending.append(item)
    print(
        json.dumps(
            {
                "known": len(items),
                "invalid_reports": invalid,
                "missing": missing,
                "eligible": len(pending),
                "bytes": sum(i["bytes"] for i in pending),
            }
        ),
        flush=True,
    )
    if not apply:
        return
    if not pending:
        if missing:
            raise SystemExit(1)
        return
    cold.mkdir(mode=0o700, exist_ok=True)

    def process(item):
        try:
            if shutil.disk_usage(root).free < FREE_FLOOR + GIB:
                raise OSError("free-space floor")
            return pack(raw, item, cutoff)
        except (ValueError, OSError, zlib.error) as e:
            print("Held", item["sha256"], type(e).__name__, flush=True)
            return -1

    with (cold / ".worker").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with ThreadPoolExecutor(workers) as pool:
            saved = removed = errors = 0
            for i, delta in enumerate(pool.map(process, pending), 1):
                saved += max(0, delta)
                removed += delta > 0
                errors += delta < 0
                if i % 500 == 0 or i == len(pending):
                    print(
                        json.dumps(
                            {
                                "processed": i,
                                "rotated": removed,
                                "saved": saved,
                                "errors": errors,
                            }
                        ),
                        flush=True,
                    )
        if errors or missing:
            raise SystemExit(1)


if __name__ == "__main__":
    import argparse

    from common import ROOT

    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--apply", action="store_true")
    action.add_argument(
        "--restore-watch",
        metavar="DIGEST",
        help="restore and hash-check a watch report's inputs, then print its source directory",
    )
    parser.add_argument("--workers", type=int, choices=range(1, 7), default=2)
    args = parser.parse_args()
    if args.restore_watch is None:
        rotate(ROOT, args.apply, args.workers)
    else:
        from common import DATA, evidence_files, fb, sha

        if not re.fullmatch("[a-f0-9]{64}", args.restore_watch):
            parser.error("Use the full 64-character watch digest")
        report = fb.read(DATA / "watch" / (args.restore_watch + ".json"))
        sources = report["source"]
        directory = DATA / "versions" / fb.identity(sources)
        if "monitor.py" not in sources or any(
            not re.fullmatch(r"[a-zA-Z0-9_-]+[.](py|txt)", name)
            or sha(directory / name) != digest
            for name, digest in sources.items()
        ):
            raise ValueError("Missing or changed archived source")
        evidence_files(report["inputs"])
        print(directory)
