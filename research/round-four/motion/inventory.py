"""Read only the acquisition metadata of past observations, never detections."""

import json
from pathlib import Path
import re
import sqlite3
from collections import defaultdict
from urllib.parse import urlsplit


def capacity(db, runs):
    fields = defaultdict(set)
    nights, images = set(), set()
    mixed = 0
    rows = db.execute("SELECT id FROM records WHERE source='ztf' ORDER BY stamp, id")
    count = 0
    for (run,) in rows:
        if not re.fullmatch("[a-f0-9]{64}", run):
            raise ValueError("invalid run ID")
        data = json.loads((runs / (run + ".json")).read_bytes())
        date = data["params"]["date"]
        group = set()
        for k, v in data["inputs"].items():
            if k.startswith("image"):
                name = Path(urlsplit(v["url"]).path).name
                item = re.fullmatch(r"ztf_(\d{8})\d+_(\d{6})_.+\.fits", name)
                if not item or item[1] != date.replace("-", ""):
                    raise ValueError("image date mismatch")
                group.add(item[2])
                images.add(name)
        if not group:
            raise ValueError("no images")
        count += 1
        nights.add(date)
        mixed += int(len(group) > 1)
        for field in group:
            fields[field].add(date)
    # Even allowing arbitrary time spacing, a disjoint block needs two dates
    # and one common field. Ignore pixel footprint overlap, weather and quality.
    repeated = sum(len(dates) >= 2 for dates in fields.values())
    return dict(
        spent_records=count,
        unique_images=len(images),
        nights=len(nights),
        fields=len(fields),
        mixed_field_records=mixed,
        repeated_fields=repeated,
        disjoint_blocks_at_most=min(repeated, len(nights) // 2),
        fresh_blocks=0,
    )


if __name__ == "__main__":
    with sqlite3.connect("file:index.db?mode=ro", uri=True) as db:
        db.execute("pragma query_only=on")
        print(json.dumps(capacity(db, Path("../runs")), indent=2))
