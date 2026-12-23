"""Summarize only derived measurements, excluding private queue and packet contents."""

import sys, json
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seven import ROOT, S, KICS, verified, read, photometry, require
from inputs import OUT, digest, save


def summary(fold, allrows, column):
    if not fold:
        return None
    rows = np.array([r[column] for r in allrows if r[column]])
    if len(rows) < 2:
        return fold
    w = rows[:, 2] ** -2
    a = rows[:, 1]
    v = (w @ a - w * a) / (w.sum() - w)
    return dict(
        fold,
        leave_one_depth=[round(min(v), 1), round(max(v), 1)],
        quarter_jackknife_se=round(np.std(v) * np.sqrt(len(v) - 1), 1),
    )


def assess(x):
    key = x["kic"]
    raw = x["raw"]
    pixels = [t for t in x["pixels"] if t["usable"]]
    loc = [m["best"] == x["target"] for m in x["ranks"]]
    candidates = (
        len(set.intersection(*(set(t["models"][0]) for t in pixels))) if pixels else 0
    )
    vals = dict(
        kic=key,
        run=x["run"],
        period_days=x["period"],
        duration_h=x["hours"],
        main=summary(raw["primary"], raw["quarters"], 1),
        half=summary(raw["half"], raw["quarters"], 2),
        usable_stamps=len(pixels),
        common_sources=candidates,
        target_ranks_first=loc,
        tess_snr={t["method"]: t["snr"] for t in x["tests"]},
        offsets=x["offsets"],
        ruwe=x["ruwe"],
        gaia_cone=x["gaia_sha"],
    )
    if key == "12417854":
        doc = read(ROOT / "runs" / (x["run"] + ".json"))
        clock = doc["result"]
        p = x["period"]
        short = float(x["vsx"][0]["period"])
        path = verified(doc["inputs"]["curve"])
        vals["phase_sixths"] = []
        for j in range(3):
            trial = dict(clock, epoch=x["epoch"] + j * p / 6)
            y = photometry(path, trial)
            vals["phase_sixths"].extend([y["primary"]["depth"], y["half"]["depth"]])
        vals["phase_sixths"] = (
            np.array(vals["phase_sixths"]).reshape(3, 2).T.flatten().tolist()
        )
        vals["catalogue_period"] = short
        vals["period_mismatch_seconds"] = round((p - 6 * short) * 86400, 3)
    return vals


if __name__ == "__main__":
    raw = (OUT / "seven.ndjson").read_bytes()
    docs = [json.loads(line) for line in raw.splitlines()]
    require([x["kic"] for x in docs] == KICS, "wrong cohort")
    rows = [assess(x) for x in docs]
    save(
        OUT / "seven.json", dict(source=digest(raw), measurements=rows, promoted=False)
    )
    for r in rows:
        print(
            r["kic"],
            [
                [
                    r[k][v]
                    for v in (
                        "depth",
                        "median",
                        "positive",
                        "quarters",
                        "quarter_jackknife_se",
                        "leave_one_depth",
                    )
                ]
                for k in ["main", "half"]
            ],
            r.get("phase_sixths", ""),
            r["ruwe"],
        )
