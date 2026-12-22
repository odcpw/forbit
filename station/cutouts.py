"""Lossless cold storage for verified watch and retired lab TESSCut ZIPs.

The digest always names the original ZIP. A missing or damaged cold
object is never a successful read.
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
# A zlib stream never starts with this prefix. The original digest remains
# independent of the on-disk format, so mixed generations are safe.
MAGIC = b"fOrbit-T1"
WIDTH_BYTES = 2


def _pattern(digits):
    decimal = rf"\.\d{{{digits}}}"
    return re.compile(
        r"https://mast\.stsci\.edu/tesscut/api/v0\.1/astrocut\?"
        + r"ra=\d{1,3}"
        + decimal
        + r"&dec=-?\d{1,2}"
        + decimal
        + r"&x=9&y=9&units=px&sector=(\d+)"
    )


URL, LAB_URL = _pattern(6), _pattern(7)


def eligible(item, pattern=URL):
    return (
        isinstance(item, dict)
        and isinstance(item.get("url"), str)
        and pattern.fullmatch(item["url"]) is not None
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
    return _decode(path, item["sha256"], item["bytes"])


def _transpose(data, width, *, undo=False):
    """Transpose complete rows only, preserving every ZIP and FITS framing byte."""
    import numpy as np

    count = len(data) // width * width
    shape = (width, -1) if undo else (-1, width)
    rows = np.frombuffer(data, dtype="u1", count=count).reshape(shape)
    return rows.T.tobytes() + data[count:]


def encode(data, *, original=None):
    """Use FITS table stride as a compression hint, never to parse the data."""
    plain = zlib.compress(data, 1) if original is None else original
    if not data.startswith(b"PK\x03\x04") or data[8:10] != b"\0\0":
        return plain
    match = re.search(rb"NAXIS1  = +([0-9]{1,5})(?![0-9])", data[:262144])
    width = int(match[1]) if match else 0
    if not 2 <= width <= min(65535, len(data) // 2):
        return plain
    header = MAGIC + width.to_bytes(WIDTH_BYTES, "big")
    candidate = header + zlib.compress(_transpose(data, width), 1)
    return candidate if len(candidate) < len(plain) else plain


def _decode(path, digest, size=None):
    _regular(path, LIMIT)
    encoded = path.read_bytes()
    width = None
    if encoded.startswith(MAGIC):
        offset = len(MAGIC) + WIDTH_BYTES
        width = int.from_bytes(encoded[len(MAGIC) : offset], "big")
        encoded = encoded[offset:]
    decoder = zlib.decompressobj()
    bound = LIMIT if size is None else min(size, LIMIT)
    if bound <= 0:
        raise ValueError("invalid cutout size")
    data = decoder.decompress(encoded, bound + 1)
    if width is not None:
        if not (2 <= width <= len(data) // 2 and len(data) <= bound):
            raise ValueError("invalid cutout stride or size")
        data = _transpose(data, width, undo=True)
    if (
        not decoder.eof
        or decoder.unused_data
        or len(data) > LIMIT
        or (size is not None and len(data) != size)
        or hashlib.sha256(data).hexdigest() != digest
    ):
        raise ValueError("cold cutout failed original SHA-256 or length check")
    return data


def read_digest(path):
    """Allow archived field studies with only the original digest to replay."""
    if not re.fullmatch("[0-9a-f]{64}", path.name):
        raise ValueError("Bad cutout digest")
    try:
        _regular(path, LIMIT)
        data = path.read_bytes()
    except FileNotFoundError:
        cold = path.parent.parent / "packed-tess"
        if path.parent.name != "raw" or cold.is_symlink():
            raise
        return _decode(cold / path.name, path.name)
    if hashlib.sha256(data).hexdigest() != path.name:
        raise ValueError("Changed cutout")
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
    if not (eligible(item) or eligible(item, LAB_URL)):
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


def pack(raw, item, cutoff, *, lab_guard=None):
    if not eligible(item, LAB_URL if lab_guard is not None else URL):
        raise ValueError("not a matching cutout")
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
        encoded = encode(data)
        if len(encoded) >= len(data):
            return 0
        _install(packed, encoded)
    # Verify from the installed object, never just the in-memory compressor.
    verified = _regular(packed, LIMIT)
    if (lab_guard is not None and verified.st_nlink != 1) or _inflate(
        packed, item
    ) != data:
        raise ValueError("cutout round trip failed")
    with _lock(cold):
        if lab_guard is not None and not lab_guard(item):
            return 0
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


def rotate(root, apply, workers, *, lab=False):
    import shutil
    from concurrent.futures import ThreadPoolExecutor

    from archive_space import FREE_FLOOR, GIB

    raw = root / "raw"
    cold = root / "packed-tess"
    cutoff = time.time() - HOT
    guard = None
    if lab:
        import lab_cutouts

        cutoff = time.time() - lab_cutouts.HOT
        items, invalid, guard = lab_cutouts.inventory(root, cutoff)
    else:
        items, invalid = inputs(root)
    pending = []
    missing = 0
    for key, item in items.items():
        path = raw / key
        if not path.exists():
            retired = not lab and (root / "replay" / key).is_file()
            missing += not (cold / key).is_file() and not retired
        else:
            s = path.lstat()
            if s.st_ctime < cutoff and stat.S_ISREG(s.st_mode) and s.st_nlink == 1:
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
    if lab and (invalid or missing or cold.is_symlink() or raw.is_symlink()):
        raise SystemExit("Lab inventory incomplete or unsafe")
    if not pending:
        if missing:
            raise SystemExit(1)
        return
    cold.mkdir(mode=0o700, exist_ok=True)

    def process(item):
        try:
            if shutil.disk_usage(root).free < FREE_FLOOR + GIB:
                raise OSError("free-space floor")
            return pack(raw, item, cutoff, lab_guard=guard)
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
    action.add_argument(
        "--restore-lab",
        metavar="DIGEST",
        help="restore one original lab packet's TESS cutouts",
    )
    parser.add_argument(
        "--lab",
        action="store_true",
        help="inventory terminal lab cutouts instead of watch inputs",
    )
    parser.add_argument("--workers", type=int, choices=range(1, 7), default=2)
    args = parser.parse_args()
    if args.restore_lab:
        import lab_cutouts

        doc = lab_cutouts._report(ROOT / "station/lab", args.restore_lab)
        if doc["program"] != "TESS":
            parser.error("Expected a TESS packet")
        directory = lab_cutouts.software(ROOT / "station", doc)
        for item in doc["inputs"]:
            if eligible(item, LAB_URL):
                ensure(ROOT / "raw", item)
                data = (ROOT / "raw" / item["sha256"]).read_bytes()
                if (
                    len(data) != item["bytes"]
                    or hashlib.sha256(data).hexdigest() != item["sha256"]
                ):
                    raise ValueError("Lab input mismatch")
        print(directory)
    elif args.restore_watch is None:
        rotate(ROOT, args.apply, args.workers, lab=args.lab)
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
