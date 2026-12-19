"""Manually transcode a bounded batch of digest-named TESS cold masters."""

import argparse
import fcntl
import json
import os
import re
import tempfile
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import cutouts
from archive_space import archive_has_room

KEY = re.compile("[a-f0-9]{64}")


def _identity(path):
    st = cutouts._regular(path, cutouts.LIMIT)
    if st.st_nlink != 1 or not KEY.fullmatch(path.name):
        raise ValueError("unsafe packed master")
    return st.st_dev, st.st_ino, st.st_ctime_ns, st.st_size


def convert(path, *, legacy=False, apply=False):
    """Verify both sides. Positive return is space saved, negative is growth."""
    before = _identity(path)
    with path.open("rb") as f:
        shuffled = f.read(len(cutouts.MAGIC)) == cutouts.MAGIC
    if shuffled != legacy:
        return 0
    raw = cutouts._decode(path, path.name)
    if not raw.startswith(b"PK\x03\x04"):
        raise ValueError("not an archive")
    if legacy:
        blob = zlib.compress(raw, 1)
    else:
        blob = cutouts.encode(raw, original=path.read_bytes())
        if not blob.startswith(cutouts.MAGIC):
            return 0
    if len(blob) > cutouts.LIMIT:
        raise ValueError("encoded cutout too large")
    delta = before[-1] - len(blob)
    if not apply:
        return delta
    cold = path.parent
    with tempfile.NamedTemporaryFile(dir=cold, prefix=".repack-", delete=False) as temp:
        tmp = Path(temp.name)
        try:
            temp.write(blob)
            temp.flush()
            os.fsync(temp.fileno())
            staged = os.fstat(temp.fileno())
            if cutouts._decode(tmp, path.name, len(raw)) != raw:
                raise ValueError("repack round trip failed")
            with cutouts._lock(cold):
                check = cutouts._regular(tmp, cutouts.LIMIT)
                if (
                    _identity(path) != before
                    or check.st_nlink != 1
                    or not os.path.samestat(staged, check)
                    or staged.st_ctime_ns != check.st_ctime_ns
                ):
                    raise ValueError("concurrent cutout change")
                os.replace(tmp, path)
                with cutouts._directory(cold) as fd:
                    os.fsync(fd)
        finally:
            tmp.unlink(missing_ok=True)
    return delta


def main():
    from common import ROOT

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--apply", action="store_true", help="replace verified copies atomically"
    )
    p.add_argument(
        "--legacy", action="store_true", help="restore the plain zlib format"
    )
    p.add_argument("--limit", type=int, default=500)
    p.add_argument("--workers", type=int, choices=range(1, 7), default=2)
    cursor = p.add_mutually_exclusive_group()
    cursor.add_argument("--after", help="resume strictly after this SHA-256")
    cursor.add_argument("--only", help="one specific master by original SHA-256")
    args = p.parse_args()
    if args.limit < 1 or any(
        value is not None and not KEY.fullmatch(value)
        for value in (args.after, args.only)
    ):
        p.error("use a positive limit and full SHA-256 digests")
    cold = ROOT / "packed-tess"
    if cold.is_symlink() or not cold.is_dir():
        p.error("unsafe or missing packed-tess")
    with (cold / ".repack").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        paths = (
            [cold / args.only]
            if args.only
            else sorted(
                path
                for path in cold.iterdir()
                if KEY.fullmatch(path.name) and path.name > (args.after or "")
            )
        )
        plan = []
        for path in paths:
            _identity(path)
            with path.open("rb") as f:
                shuffled = f.read(len(cutouts.MAGIC)) == cutouts.MAGIC
            if shuffled == args.legacy:
                plan.append(path)
                if len(plan) == args.limit:
                    break
        print(
            json.dumps(dict(eligible=len(plan), apply=args.apply, legacy=args.legacy)),
            flush=True,
        )

        def one(path):
            if args.apply and not archive_has_room(ROOT):
                raise OSError("archive reserve")
            return convert(path, legacy=args.legacy, apply=args.apply)

        total = changed = 0
        with ThreadPoolExecutor(args.workers) as pool:
            for count, delta in enumerate(pool.map(one, plan), 1):
                total += delta
                changed += int(delta != 0)
                if count % 100 == 0 or count == len(plan):
                    print(
                        json.dumps(
                            dict(
                                processed=count,
                                changed=changed,
                                saved_bytes=total,
                                after=plan[count - 1].name,
                            )
                        ),
                        flush=True,
                    )


if __name__ == "__main__":
    main()
