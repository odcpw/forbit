"""Read an already studied cohort in bounded batches. Output stays private."""

import hashlib
import json
import sqlite3
import sys
from collections import Counter
from contextlib import closing
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "controls"))
from retain import UNTIL, VERSION


def frozen(db):
    db.execute("pragma query_only=on")
    rows = []
    seen = set()
    last = 0
    roster = Counter()
    skipped = Counter()
    while True:
        batch = db.execute(
            "select rowid,kic,kind,case when stamp<=? and kind in ('binary','planet') and passed=1 then doc end from trials where rowid>? order by rowid limit 500",
            (UNTIL, last),
        ).fetchall()
        if not batch:
            break
        last = batch[-1][0]
        for _, k, kind, raw in batch:
            if not raw:
                continue
            doc = json.loads(raw)
            if doc["version"] != VERSION:
                continue
            if (
                int(doc["star"]["kic"]) != int(k)
                or kind != doc["kind"]
                or not doc["passed"]
                or k in seen
            ):
                raise ValueError("bad trial")
            seen.add(k)
            ext = doc["paths"].get("extended")
            p = doc["params"].get("period", 0)
            if not (
                doc["trials"] > 0
                and ext
                and ext["flags"] == []
                and 60 <= p <= 200
                and abs(ext["period"] / p - 1) < 0.0002
            ):
                continue
            if doc["star"]["planets"]:
                skipped[kind] += 1
                continue
            h = doc["sha256"]
            order = hashlib.sha256(("long-review-17/" + h).encode()).hexdigest()
            roster[kind] += 1
            rows.append(
                [
                    kind,
                    order,
                    {
                        "locator": [int(k), doc["bytes"], h, None],
                        "kind": kind,
                        "params": doc["params"],
                        "ext": ext,
                    },
                ]
            )
    selected = [
        r
        for g in ("planet", "binary")
        for r in sorted([x for x in rows if x[0] == g], key=lambda x: x[1])[:48]
    ]
    if len({x[1] for x in selected}) != len(selected):
        raise ValueError("duplicate exposure")
    return {
        "eligible": roster,
        "excluded_known": skipped,
        "rows": [r[2] for r in selected],
    }


if __name__ == "__main__":
    with closing(sqlite3.connect("file:index.db?mode=ro", uri=True, timeout=2)) as db:
        print(json.dumps(frozen(db), sort_keys=True, allow_nan=False))
