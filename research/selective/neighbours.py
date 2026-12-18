"""Check shared identifiers and nearby TESS footprints without reading any flux."""

from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from frames import ARCSEC, snapshot, xyz


def audit(root):
    station = root / "station"
    folder = station / "joint"
    with snapshot(station / "index.db") as db:
        sky = {
            str(k): (ra, dec)
            for k, ra, dec in db.execute("select kic,ra,dec from stars")
        }

    # Include every requested pilot field, even a failed extraction.
    roster = json.loads((folder / "pixels18.json").read_bytes())
    positions = [("cutouts", row["info"]["kic"], set(row["sectors"])) for row in roster]
    with snapshot(folder / "qlp.sqlite") as db:
        positions.extend(
            ("qlp", str(k), {sector})
            for k, sector in db.execute(
                "select kic,json_extract(metadata,'$.sector') from measurements"
            )
        )
    with snapshot(folder / "measurements.sqlite") as db:
        positions.extend(
            ("historical", str(k), {v["sector"] for v in json.loads(visits)})
            for k, visits in db.execute(
                "select kic,json_extract(metadata,'$.quality') from measurements"
            )
        )
    if len({k for _, k, _ in positions}) != len(positions):
        raise ValueError("KIC repeated across development samples")
    vector = xyz(*zip(*(sky[k] for _, k, _ in positions)))
    close = {}
    for i, j in cKDTree(vector).query_pairs(2 * np.sin(360 * ARCSEC / 2)):
        a, _, sectors_a = positions[i]
        b, _, sectors_b = positions[j]
        row = close.setdefault(f"{a}/{b}", Counter())
        row["pairs_within_360_arcsec"] += 1
        if sectors_a & sectors_b:
            row["also_same_sector"] += 1
            distance = 2 * np.arcsin(np.linalg.norm(vector[i] - vector[j]) / 2) / ARCSEC
            row["same_sector_within_21_arcsec"] += int(distance <= 21)
            row["nearest_same_sector_arcsec"] = min(
                round(float(distance), 2), row.get("nearest_same_sector_arcsec", 360)
            )
    return dict(distinct_kic=Counter(a for a, _, _ in positions), nearby=close)


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1])), sort_keys=True, indent=2))
