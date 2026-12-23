"""Losslessly pack superseded, ineligible Kepler drafts. No raw data removal."""

import argparse
from collections import defaultdict
from contextlib import closing
import fcntl
import hashlib
import json
import lzma
import os
import re
import sqlite3
import time

import cutouts

KEY = re.compile("[0-9a-f]{64}")
MAX = 256 * 1024


def check(key, raw):
    doc = json.loads(raw)
    if (
        hashlib.sha256(
            json.dumps(doc, sort_keys=True, allow_nan=False).encode()
        ).hexdigest()
        != key
    ):
        raise ValueError("report digest changed")
    return doc


def read(db, key):
    row = db.execute(
        """select data,at,n,sha from entries join blocks on block=blocks.id
                     where digest=?""",
        (key,),
    ).fetchone()
    if not row:
        raise ValueError("no archived revision")
    blob, start, n, h = row
    raw = lzma.decompress(blob, memlimit=32 * 2**20)[start : start + n]
    if len(raw) != n or hashlib.sha256(raw).digest() != h:
        raise ValueError("changed archive")
    check(key, raw)
    return raw


def pin(index):
    return {
        row[0]
        for row in index.execute(
            "select digest from lab_result union select digest from expert_log"
        )
    }


def pack(index, db, group):
    # SQLite's synchronous commit precedes decompression and byte comparison
    # from the installed database. A retry may find a committed block already.
    keys = [p.stem for p, _, _ in group]
    existing = {
        x[0]
        for x in db.execute(
            "select digest from entries where digest in ("
            + ",".join("?" * len(keys))
            + ")",
            keys,
        )
    }
    new = [(p.stem, raw) for p, _, raw in group if p.stem not in existing]
    if new:
        blob = lzma.compress(b"".join(raw for key, raw in new), preset=1)
        with db:
            block = db.execute("insert into blocks(data) values(?)", (blob,)).lastrowid
            start = 0
            for key, raw in new:
                db.execute(
                    "insert into entries values(?,?,?,?,?)",
                    (key, block, start, len(raw), hashlib.sha256(raw).digest()),
                )
                start += len(raw)
    blocks = {}
    for p, _, raw in group:
        block, start, n, h = db.execute(
            "select block,at,n,sha from entries where digest=?", (p.stem,)
        ).fetchone()
        if block not in blocks:
            stored = db.execute(
                "select data from blocks where id=?", (block,)
            ).fetchone()[0]
            blocks[block] = lzma.decompress(stored, memlimit=32 * 2**20)
        if blocks[block][start : start + n] != raw or hashlib.sha256(raw).digest() != h:
            raise ValueError("failed round trip")
    count = size = 0
    # The Kepler writer acquires this same SQLite lock before checking the path.
    # No compression or network work under the survey lock.
    with index:
        index.execute("begin immediate")
        held = pin(index)
        for p, before, raw in group:
            now = p.lstat()
            if (
                p.stem in held
                or now.st_nlink != 1
                or not os.path.samestat(before, now)
                or before.st_ctime_ns != now.st_ctime_ns
            ):
                continue
            p.unlink()
            count += 1
            size += len(raw)
    return count, size


def rotate(station, apply, age=3600, limit=None):
    path = station / "revisions.sqlite"
    folder = station / "lab"
    if folder.is_symlink() or path.is_symlink():
        raise ValueError("unexpected symlink")
    cutoff = time.time() - age
    mode = "rw" if apply else "ro"
    groups = defaultdict(list)
    with (
        closing(
            sqlite3.connect(
                (station / "index.db").as_uri() + "?mode=" + mode, uri=True, timeout=8
            )
        ) as index,
        closing(sqlite3.connect(path if apply else ":memory:")) as db,
    ):
        db.executescript("""pragma synchronous=full;
        create table if not exists blocks(id integer primary key,data blob not null);
        create table if not exists entries(digest text primary key,block integer,at integer,n integer,sha blob) without rowid;""")
        pinned = pin(index)
        targets = {
            row[0]
            for row in index.execute(
                "select target from lab_result where lane='Kepler'"
            )
        }
        done = size = seen = held = 0

        def flush(items):
            nonlocal done, size
            k, z = (
                pack(index, db, items)
                if apply
                else (len(items), sum(len(r) for _, _, r in items))
            )
            done += k
            size += z
            items.clear()

        for p in folder.glob("*.json"):
            if not KEY.fullmatch(p.stem) or p.stem in pinned:
                continue
            st = p.lstat()
            if (
                st.st_ctime >= cutoff
                or st.st_nlink != 1
                or not 0 < st.st_size <= MAX
                or p.is_symlink()
            ):
                continue
            raw = p.read_bytes()
            doc = check(p.stem, raw)
            if (
                doc.get("program") != "Kepler"
                or doc.get("disposition") != "incomplete"
                or doc.get("target") not in targets
                or doc["review"]["transmission"] != "disabled"
                or "Ineligible for submission" not in doc["review"]["holds"]
            ):
                held += 1
                continue
            items = groups[doc["target"]]
            items.append((p, st, raw))
            seen += 1
            if len(items) >= 20:
                flush(items)
            if seen % 25000 == 0:
                print(json.dumps(dict(processed=done, bytes=size)), flush=True)
            if limit and seen >= limit:
                break
        for items in groups.values():
            if items:
                flush(items)
        if apply:
            with cutouts._directory(folder) as fd:
                os.fsync(fd)
        return dict(
            apply=apply,
            revisions=done,
            bytes=size,
            held=held,
            archive=path.stat().st_size if path.exists() else 0,
        )


if __name__ == "__main__":
    from common import DATA

    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--apply", action="store_true")
    options.add_argument("--restore", metavar="DIGEST")
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    with (DATA / ".revisions.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if args.restore:
            if not KEY.fullmatch(args.restore):
                parser.error("invalid digest")
            with closing(
                sqlite3.connect(
                    (DATA / "revisions.sqlite").as_uri() + "?mode=ro", uri=True
                )
            ) as c:
                raw = read(c, args.restore)
                dest = DATA / "lab" / (args.restore + ".json")
                cutouts._install(dest, raw)
                if dest.read_bytes() != raw:
                    raise ValueError("restore conflict")
                print(dest)
        else:
            print(json.dumps(rotate(DATA, args.apply, limit=args.limit)))
