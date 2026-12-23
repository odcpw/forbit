"""Private exposure audit for a reserve. Run on the station, outside the repo."""

import json
from pathlib import Path
import sqlite3

db = Path.home() / ".local/share/forbit/station/index.db"
c = sqlite3.connect(db.as_uri() + "?mode=ro", uri=True, timeout=6)
c.execute("begin")
sky = list(c.execute("select distinct ra,dec from visits join stars using(kic)"))
for (blob,) in c.execute("select sky from tile_ref"):
    sky.extend(json.loads(blob))
print(json.dumps(sky, allow_nan=False))
