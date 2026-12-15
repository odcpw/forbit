"""Export only positions in the station Kepler target table for local overlap rejection."""

import json
import sqlite3

db = sqlite3.connect("file:index.db?mode=ro", uri=True)
rows = list(
    db.execute(
        "select ra,dec from stars where ra is not null and dec is not null order by kic"
    )
)
if len(rows) < 90000:
    raise ValueError("incomplete Kepler positions")
print(json.dumps(rows, allow_nan=False))
