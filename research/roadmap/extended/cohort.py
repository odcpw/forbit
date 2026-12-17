"""Export the original operator window from the read-only station index."""

import json
import sqlite3
from contextlib import closing

START = "2026-12-16T10:49:00+00:00"
END = "2026-12-17T10:49:00+00:00"


def select(db):
    rows = []
    for k, note, ident, digest, screen, profile in db.execute(
        """select n.kic,n.id,s.id,p.digest,s.doc,p.payload from news n
           join profiles p on p.kic=n.kic join screens s on s.kic=n.kic
           where n.category='Extended period' and n.stamp>=? and n.stamp<?
           order by n.stamp,n.id""",
        (START, END),
    ):
        result = json.loads(screen)["result"]
        ext = json.loads(profile)["extended"]
        if not (
            ident == digest
            and note == digest + "-period"
            and int(k) == int(result["kic"])
            and ext == result["extended"]
        ):
            raise ValueError("mismatched source")
        rows.append(
            {
                "kic": int(k),
                "ident": ident,
                "sha256": result["sha256"],
                "size": result["bytes"],
                "ext": ext,
                "primary": result["period"],
            }
        )
    if not len(rows) == len({x["kic"] for x in rows}) == 22:
        raise ValueError("changed membership")
    return rows


if __name__ == "__main__":
    with closing(sqlite3.connect("file:index.db?mode=ro", uri=True)) as db:
        db.execute("pragma query_only=on")
        print(json.dumps(select(db), sort_keys=True, allow_nan=False))
