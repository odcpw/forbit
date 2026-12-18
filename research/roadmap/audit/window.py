"""Repeat the full Kepler routing census for the next two time windows."""

import hashlib
import json
import sqlite3
import sys
from collections import Counter, defaultdict
from contextlib import closing
from datetime import UTC, datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from census import CUTOFF, digest, link, require

START = "2026-12-18T09:19:00+00:00"
END = "2026-12-18T14:45:00+00:00"


def window(db, lower, upper, now):
    require(datetime.fromisoformat(upper) <= now, "window not closed")
    frame, links = hashlib.sha256(), hashlib.sha256()
    paths, versions = defaultdict(Counter), Counter()
    count = 0
    previous = None
    for k, sid, queued, control, trials, stamp, data in db.execute(
        "select kic,id,promoted,audit,trials,stamp,doc from screens "
        "where stamp>=? and stamp<? order by kic",
        (lower, upper),
    ):
        doc = json.loads(data)
        r = doc["result"]
        require(
            previous != k
            and digest(doc) == sid
            and int(r["kic"]) == int(k)
            and doc["created"] == stamp
            and trials == r["trials"],
            "screen",
        )
        require(
            bool(queued) == (r["status"] in ("Queued for review", "Audit queued"))
            and bool(control) == (r["status"] == "Audit queued"),
            "routing",
        )
        previous = k
        frame.update(sid.encode())
        count += 1
        path = r.get("path", "no fit" if not trials else "unrecorded")
        kind = "control" if control else "science" if queued else "other"
        lane = paths[kind + " / " + path]
        versions[r.get("grid", "absent")] += 1
        lane.update(
            screens=1,
            searched=int(trials > 0),
            masked=int("masked" in r),
            extended=int("extended" in r),
            clear=int("extended" in r and not r["extended"]["flags"]),
        )
        if queued:
            link(db, k, sid, lane, links)
    total = sum(paths.values(), Counter())
    routed = sum(
        c["screens"] for lane, c in paths.items() if not lane.startswith("other /")
    )
    require(
        count == total["screens"]
        and routed == total["cpu"] + total["pending"] + total["unlinked"],
        "routing balance",
    )
    return {
        "from": lower,
        "until": upper,
        "frame": frame.hexdigest(),
        "lineage": links.hexdigest(),
        "grids": versions,
        "paths": paths,
        "totals": total,
    }


def trace(db, initial):
    db.execute("pragma query_only=on")
    db.execute("begin")
    old = json.loads((HERE / "cells.json").read_text())
    require(old["cutoff"] == CUTOFF, "old endpoint")
    earlier = hashlib.sha256()
    for (sid,) in db.execute(
        "select id from screens where stamp<? order by kic", (CUTOFF,)
    ):
        earlier.update(sid.encode())
    now = datetime.now(UTC)
    out = {
        "as_of": now.isoformat(),
        "earlier_intact": earlier.hexdigest() == old["screen_frame"],
        "recent": window(db, CUTOFF, START, now),
    }
    if initial:
        out["recent_intact"] = out["recent"]["frame"] == initial["recent"]["frame"]
        out["during"] = window(db, START, END, now)
    return out


if __name__ == "__main__":
    initial = json.loads(Path(sys.argv[1]).read_text()) if len(sys.argv) == 2 else None
    with closing(sqlite3.connect("file:index.db?mode=ro", uri=True)) as db:
        print(json.dumps(trace(db, initial), sort_keys=True, allow_nan=False, indent=2))
