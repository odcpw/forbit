"""Offline migration of replaceable light curves to smaller rolling windows."""

import argparse
from contextlib import closing
import json
import os
import sqlite3
import tempfile
import zlib
from hashlib import sha256

import reservoir as store


def shrink(name, apply):
    with (
        store.lock(name),
        store.lock("analysis"),
        store.lock("secondary"),
        store.lock("comparison"),
        store.admission(),
    ):
        path = store.path(name)
        if path.is_symlink() or not path.is_file() or path.stat().st_nlink != 1:
            raise ValueError("unsafe database path")
        original = path.stat()
        if original.st_size <= store.LIMITS[name]:
            return {"database": name, "within_budget": True}
        required = store.protected(name)
        wanted = {"curves"} if name == "kepler" else {"curves", "manifest", "ready"}
        with closing(store.read(path)) as old:
            if old.execute("pragma journal_mode").fetchone() != ("delete",):
                raise ValueError("expected an offline rollback-journal database")
            objects = dict(
                old.execute("select name,sql from sqlite_master where sql is not null")
            )
            if objects.keys() != wanted:
                raise ValueError("unknown cache schema")
            rows = list(
                old.execute(
                    "select rowid,digest,length(data) from curves order by rowid desc"
                )
            )
        chosen = {i for i, d, _ in rows if d in required}
        if len(chosen) != len(required):
            raise ValueError("unavailable blind study inputs")
        budget = int(store.LIMITS[name] * 0.80) - sum(
            z for i, _, z in rows if i in chosen
        )
        for i, _, size in rows:
            if i in chosen:
                continue
            if size > budget:
                break
            budget -= size
            chosen.add(i)
        if not chosen or max(chosen) != rows[0][0]:
            raise ValueError("cannot preserve high water mark")
        out = dict(
            database=name,
            before=original.st_size,
            rows=len(rows),
            retained=len(chosen),
            pinned=len(required),
        )
        if not apply:
            return out
        with tempfile.TemporaryDirectory(dir=path.parent) as td:
            tmp = os.path.join(td, name + ".sqlite")
            with closing(sqlite3.connect(tmp, uri=True)) as dest:
                dest.execute("attach database ? as src", (path.as_uri() + "?mode=ro",))
                dest.execute("pragma temp_store=memory")
                with dest:
                    dest.execute(objects["curves"])
                    if name == "k2":
                        dest.execute(objects["manifest"])
                        dest.execute(
                            "insert into main.manifest(rowid,url,campaign,due,attempts) select rowid,* from src.manifest"
                        )
                        dest.execute(objects["ready"])
                        for a, b in (("main", "src"), ("src", "main")):
                            if dest.execute(
                                f"select rowid,* from {a}.manifest except select rowid,* from {b}.manifest limit 1"
                            ).fetchone():
                                raise ValueError("K2 manifest changed")
                    for i in sorted(chosen):
                        dest.execute(
                            "insert into main.curves(rowid,k,stamp,digest,origin,bytes,data) select rowid,* from src.curves where rowid=?",
                            (i,),
                        )
                if dest.execute("pragma main.integrity_check").fetchall() != [("ok",)]:
                    raise ValueError("invalid compacted database")
                found = set()
                for (
                    i,
                    digest,
                    size,
                    blob,
                    ok,
                ) in dest.execute("""select m.rowid,m.digest,m.bytes,m.data,
                    m.k=s.k and m.stamp=s.stamp and m.digest=s.digest and m.origin=s.origin and m.data=s.data and m.bytes=s.bytes
                    from main.curves m join src.curves s on m.rowid=s.rowid"""):
                    raw = zlib.decompress(blob)
                    if not ok or len(raw) != size or sha256(raw).hexdigest() != digest:
                        raise ValueError("bad curve")
                    found.add(i)
                if chosen != found:
                    raise ValueError("incomplete migration")
            out["after"] = os.stat(tmp).st_size
            if (
                out["after"] > store.LIMITS[name]
                or path.stat().st_ctime_ns != original.st_ctime_ns
                or required != store.protected(name)
            ):
                raise ValueError("changed source or size")
            os.chmod(tmp, 0o600)
            with open(tmp, "rb") as f:
                os.fsync(f.fileno())
            os.replace(tmp, path)
            fd = os.open(path.parent, os.O_DIRECTORY)
            try:
                os.fsync(fd)
            finally:
                os.close(fd)
        return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    for db in ("kepler", "k2"):
        print(json.dumps(shrink(db, args.apply)), flush=True)
