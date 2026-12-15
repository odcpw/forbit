"""Read only the EPIC numbers previously acquired or attempted by the live K2 feed."""

import json
import re
import sqlite3

db = sqlite3.connect("file:reservoir/k2.sqlite?mode=ro", uri=True)
ids = set()
for (url,) in db.execute("SELECT url FROM manifest WHERE attempts>0 OR due>0"):
    ids.add(re.search(r"ktwo(\d+)-c\d+_llc\.fits$", url)[1])
print(json.dumps(sorted(ids)))
