"""Post-hoc test of a 13:10 coincidence on the two stars near KOI 917."""

import sys
from pathlib import Path
import json
import hashlib
import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
from binaries import ROOT, read, verified, require, save, OUT
from seven import vetting


def run(row):
    doc = read(ROOT / "runs" / (row["run"] + ".json"))
    r = doc["result"]
    require(
        str(r["kic"]) == row["kic"] and r["period"] == row["period"], "wrong signal"
    )
    with fits.open(verified(doc["inputs"]["curve"]), memmap=False) as hd:
        data = vetting.samples(hd[1].data)
    out = []
    # Compare each of the thirteen putative primary dips and counter-dips
    # with its adjacent quadratures, giving each quarter one vote.
    for clock in (row["period"] / 13, row["published"] / 10):
        offsets = []
        for q in np.unique(data[4]):
            t, y = data[:2, data[4] == q]
            x = ((t - r["epoch"]) / clock + 0.25) % 13 - 0.25
            levels = []
            for j in range(26):
                dx = (x - j / 2 + 6.5) % 13 - 6.5
                valley = y[abs(dx) < 0.08]
                side = y[abs(abs(dx) - 0.25) < 0.08]
                levels.append(
                    round(float(1e6 * (np.median(side) - np.median(valley))), 1)
                    if min(len(valley), len(side)) >= 5
                    else None
                )
            offsets.append([int(q), levels])
        out.append(dict(days=clock, offsets=offsets))
    return dict(run=row["run"], epoch=r["epoch"], models=out)


if __name__ == "__main__":
    b = Path(__file__).with_name("near13.json").read_bytes()
    require(
        hashlib.sha256(b).hexdigest()
        == "ff9b291297761d34db22a9a75a1f768cb250e5f2db9e9a5f6e369b16c7542fdd",
        "prior",
    )
    out = run(json.loads(b)[0])
    save(OUT / "shortclock.json", out)
    for model in out["models"]:
        levels = np.array([v for _, v in model["offsets"]], dtype=float)
        print(model["days"], levels.shape, np.round(np.nanmedian(levels, axis=0), 1))
        print("positive counts", np.sum(levels > 0, axis=0))
