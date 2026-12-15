"""Read only night and position metadata from the station's existing ZTF archive."""

import json
import re
import sqlite3
from datetime import date
from pathlib import Path


def inventory():
    obs, fields = set(), set()
    with sqlite3.connect("file:index.db?mode=ro", uri=True) as db:
        db.execute("PRAGMA query_only=on")
        rows = db.execute(
            """SELECT id, 0 FROM records WHERE source='ztf'
               UNION ALL SELECT digest, 1 FROM partial_stacks"""
        )
        for key, partial in rows:
            if not re.fullmatch("[0-9a-f]{64}", key):
                raise ValueError("invalid run")
            folder = Path(".") if partial else Path("../runs")
            doc = json.loads((folder / (key + ".json")).read_bytes())
            p = doc["params"]
            day = date.fromisoformat(p["date"])
            obs.add((float(p["ra"]), float(p["dec"]), day.isoformat()))
            for name, frame in doc["inputs"].items():
                if name.startswith("image"):
                    match = re.search(r"/ztf_(\d{8})\d+_(\d{6})_", frame["url"])
                    if not match or match[1] != day.strftime("%Y%m%d"):
                        raise ValueError("date disagreement")
                    fields.add(match[2])
    if not obs or not fields:
        raise ValueError("no survey history")
    return {"used": sorted(obs), "fields": sorted(fields)}


if __name__ == "__main__":
    print(json.dumps(inventory()))
