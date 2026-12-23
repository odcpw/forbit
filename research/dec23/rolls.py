"""Check aperture dependence and a short-period alias without retuning any clock."""

import sys, json
from pathlib import Path
import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seven import read, verified, vetting
from inputs import OUT, ROOT, digest, require, save


def alternating(row):
    # One robust paired difference per short cycle. In a short-period binary
    # geometry, the other dip can contaminate a wide local continuum.
    doc = read(ROOT / "runs" / (row["run"] + ".json"))
    with fits.open(verified(doc["inputs"]["curve"])) as hd:
        a = vetting.samples(hd[1].data)
    p = row["period"] / 3
    out = []
    for q in np.unique(a[4]):
        t, y = a[:2, a[4] == q]
        phase = (t - row["epoch"]) / p
        cycle = np.floor(phase + 0.25)
        dx = phase - cycle
        contrasts = []
        for i in np.unique(cycle):
            j = cycle == i
            # Compare equal windows with no model of a shared baseline.
            primary = y[j & (abs(dx) < 0.08)]
            secondary = y[j & (abs(dx - 0.5) < 0.08)]
            if min(len(primary), len(secondary)):
                contrasts.append((np.mean(secondary) - np.mean(primary)) * 1e6)
        if len(contrasts):
            out.append(
                [
                    int(q),
                    len(contrasts),
                    int(sum(v > 0 for v in contrasts)),
                    round(float(np.median(contrasts)), 1),
                ]
            )
    return out


def report(row):
    quarters = [a[0] for a in row["raw"]["quarters"] if a[1]]
    models = []
    for p in row["pixels"]:
        if p["usable"]:
            scores = [m[row["target"]] for m in p["models"]]
            margins = [
                round(
                    m[row["target"]]
                    - max((v for k, v in m.items() if k != row["target"]), default=0.0),
                    3,
                )
                for m in p["models"]
            ]
            models.append(
                dict(q=p["q"], events=p["events"], target=scores, margin=margins)
            )
    d = dict(
        kic=row["kic"],
        quarters=quarters,
        rolls=sorted(set(q % 4 for q in quarters)),
        pixels=models,
    )
    if row["kic"] == "12417854":
        d["alternating"] = alternating(row)
    return d


if __name__ == "__main__":
    raw = (OUT / "seven.ndjson").read_bytes()
    require(
        digest(raw) == json.loads((OUT / "seven.json").read_bytes())["source"], "source"
    )
    rows = [report(json.loads(l)) for l in raw.splitlines()]
    save(OUT / "rolls.json", rows)
    for r in rows:
        print(
            r["kic"],
            r["rolls"],
            [(x["q"], x["target"][1], x["margin"][1]) for x in r["pixels"]],
            r.get("alternating"),
        )
