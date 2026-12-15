"""Snapshot only sky positions and reserved TICs for the private overlap audit."""

import hashlib
import json
import sqlite3
import sys
from pathlib import Path

station = Path.cwd()
sys.path.insert(0, str(Path.home() / ".local/opt/forbit/station/benchmark"))
from tess_reserve import exposure

db = sqlite3.connect("file:index.db?mode=ro", uri=True)
db.execute("begin")
current = exposure(db, station)
current.extend(list(db.execute("select ra,dec from records where source='ztf'")))
db.close()
previous, reserved, ids = [], [], []
for filename in sorted(station.glob("sky/*/reserved.json")):
    doc = json.loads(filename.read_bytes())
    data = (filename.parent / "used.json").read_bytes()
    if doc["exposure_sha256"] != hashlib.sha256(data).hexdigest():
        raise ValueError("station position history changed")
    previous.extend(json.loads(data))
    reserved.extend(r["sky"] for r in doc["roster"])
    ids.extend(str(int(r["tic"])) for r in doc["roster"])
if not (current and previous and ids):
    raise ValueError("missing benchmark history")
print(
    json.dumps(
        {"current": current, "previous": previous, "reserved": reserved, "ids": ids},
        allow_nan=False,
    )
)
