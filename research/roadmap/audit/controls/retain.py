"""Private spent control extracts only. Redirect stdout to an operator-only file."""

import hashlib
import json
import sqlite3
from contextlib import closing
from pathlib import Path

UNTIL = "2026-12-15T16:03:24+00:00"
VERSION = "a0b46f4837adf3c338f74a5b993016e4001264ab665e7ecb86437d53b30ab84f"


def extract(db):
    db.execute("pragma query_only=on")
    rows = []
    seen = set()
    last = 0
    locators = 0
    # Bound each read transaction by row count, even in sparse strata.
    while True:
        batch = db.execute(
            "select rowid,kic,kind,stamp,passed,case when kind='binary' and stamp<=? then doc end from trials where rowid>? order by rowid limit 500",
            (UNTIL, last),
        ).fetchall()
        if not batch:
            break
        last = batch[-1][0]
        for _, k, kind, stamp, passed, raw in batch:
            if kind != "binary" or stamp > UNTIL:
                continue
            x = json.loads(raw)
            if (
                k in seen
                or int(x["star"]["kic"]) != int(k)
                or kind != x["kind"]
                or bool(passed) != bool(x["passed"])
            ):
                raise ValueError("Ledger identity mismatch")
            seen.add(k)
            cpu = x.get("cpu") or {}
            p = x["params"]
            v = x.get("vetting") or {}
            entry = {
                "version": x["version"],
                "params": p,
                "searched": x["trials"] > 0,
                "passed": bool(passed),
                "cpu": cpu.get("status"),
                "fit": cpu.get("period"),
                "state": v.get("state"),
                "source": v.get("source"),
                "paths": {
                    b: [d.get("period"), d.get("flags") == []]
                    for b, d in x.get("paths", {}).items()
                },
            }
            if (
                x["version"] == VERSION
                and entry["searched"]
                and p.get("period")
                and cpu.get("status") == "Needs review"
                and v.get("state") == "clear"
                and abs(cpu["period"] / p["period"] - 1) < 0.0002
            ):
                entry["locator"] = [int(k), x["bytes"], x["sha256"], v]
                locators += 1
            rows.append(entry)
    if locators != 203 or len(rows) != 10041:
        raise ValueError(f"Unexpected historic counts: {locators} / {len(rows)}")
    manifests = {}
    for version in sorted({x["version"] for x in rows}):
        meta = json.loads((Path("versions") / version / "manifest.json").read_bytes())
        if (
            hashlib.sha256(
                json.dumps(meta, sort_keys=True, allow_nan=False).encode()
            ).hexdigest()
            != version
        ):
            raise ValueError("changed version")
        manifests[version] = {k: meta.get(k) for k in ("vetting", "calibrate")}
    return {"rows": rows, "manifests": manifests}


if __name__ == "__main__":
    with closing(sqlite3.connect("file:index.db?mode=ro", uri=True, timeout=2)) as db:
        print(json.dumps(extract(db), allow_nan=False, sort_keys=True))
