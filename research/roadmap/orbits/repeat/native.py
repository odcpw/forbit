"""Post-result falsification using the original two-minute exposures for all repeats."""

import csv
import json
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from score import vote

# isort: split
from observe import digest, read, require


def native(t, y, p, h, w, a):
    events = {}
    width = 2 / 1440
    near = []
    for j in range(int(np.ceil((t[0] - h) / p)), int(np.floor((t[-1] - h) / p)) + 1):
        x = t - (h + j * p)
        used = abs(x) <= min(2 * w, 0.49 * p)
        x = x[used]
        u = y[used]
        box = np.clip((w + width) / 2 - abs(x), 0, width) / width
        side = box == 0
        if sum(box**2) < 1.5 * 13 or min(sum(side & (x > 0)), sum(side & (x < 0))) < 26:
            continue
        M = np.column_stack([np.ones_like(x), x])
        trend = M @ np.linalg.lstsq(M[side], u[side], rcond=None)[0]
        events[j] = round(1e9 * float(box @ (trend - u) / (box @ box)))
        near.append(h + j * p)
    diff = [
        d - events[i + 1] for i, d in events.items() if i % 2 == 0 and i + 1 in events
    ]
    n = len(diff)
    scores = [2 * abs(d) - abs(2 * d - a) for d in diff]
    result = vote({"scores": {"primary": [True, abs(a), scores]}}, "primary")
    return {
        "events": len(events),
        "pairs": n,
        "median_ppm": round(float(np.median(list(events.values()))) / 1000, 1)
        if events
        else None,
        "contrast_ppm": round(float(np.median(diff)) / 1000, 1) if diff else None,
        "robust": result[1] if result else None,
    }, near


def run(work, context):
    first, second = (read(HERE / k) for k in ("votes.json", "follow.json"))
    early = read(work / "early.json")
    require(digest(early) == read(HERE / "lock.json")["early"], "changed forecasts")
    require(
        sha256(context.read_bytes()).hexdigest()
        == "8a25f7789d1c918d02430214492fee392e8e687a9f66127122b939426463c11c",
        "archive receipt",
    )
    with context.open() as f:
        (cat,) = list(csv.DictReader(f))
    rows = []
    for i, (a, b) in enumerate(zip(first["rows"], second["rows"], strict=True)):
        if not all((vote(x, "primary") or (0, 0))[1] > 0 for x in (a, b)):
            continue
        group, _, (p, h, w), _, effects = early[i]
        amplitude = effects["primary"][0]
        out = {"group": group, "visits": []}
        for root, ledger, lock in (
            (work, first, "lock.json"),
            (work / "next", second, "next.json"),
        ):
            plan = read(root / "plan.json")
            hashes = read(root / "later.json")
            require(
                digest(plan) == read(HERE / lock)["plan"]
                and digest(hashes) == ledger["products"],
                "input lineage",
            )
            s, tic, name = plan[i]
            file = root / "fits" / name
            require(sha256(file.read_bytes()).hexdigest() == hashes[i], "file mismatch")
            trial = {}
            with fits.open(file, memmap=False) as f:
                require(
                    f[0].header["SECTOR"] == s and f[0].header["TICID"] == int(tic),
                    "wrong target",
                )
                tab = f[1].data
                for col in ("PDCSAP_FLUX", "SAP_FLUX"):
                    t = tab["TIME"].astype(float)
                    y = tab[col].astype(float)
                    mask = (tab["QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
                    t = t[mask]
                    y = y[mask] / np.median(y[mask]) - 1
                    trial[col], times = native(t, y, p, h, w, amplitude)
                    if group == "PC":
                        require(int(tic) == int(cat["tid"]), "catalogue mismatch")
                        q = float(cat["pl_orbper"])
                        g = float(cat["pl_tranmid"]) - 2457000
                        epoch = g + round((h - g) / q) * q
                        trial["clock_only_" + col], _ = native(
                            t, y, q, epoch, w, amplitude
                        )
                        trial["width_only_" + col], _ = native(
                            t, y, p, h, float(cat["pl_trandurh"]) / 24, amplitude
                        )
                        trial["catalogue_" + col], _ = native(
                            t, y, q, epoch, float(cat["pl_trandurh"]) / 24, amplitude
                        )
                        trial["median_forecast_minus_catalogue_min"] = round(
                            float(
                                np.median(
                                    [
                                        (v - epoch - round((v - epoch) / q) * q) * 1440
                                        for v in times
                                    ]
                                )
                            ),
                            1,
                        )
            out["visits"].append(trial)
        rows.append(out)
    return rows


def summary(rows):
    if len(rows) != 8:
        raise ValueError("changed repeat count")
    return {
        c: dict(
            Counter(
                r["group"]
                for r in rows
                if c in r["visits"][0] and all(v[c]["robust"] == 1 for v in r["visits"])
            )
        )
        for c in (
            "PDCSAP_FLUX",
            "SAP_FLUX",
            "clock_only_PDCSAP_FLUX",
            "clock_only_SAP_FLUX",
            "width_only_PDCSAP_FLUX",
            "width_only_SAP_FLUX",
            "catalogue_PDCSAP_FLUX",
            "catalogue_SAP_FLUX",
        )
    }


if __name__ == "__main__":
    if len(sys.argv) > 1:
        result = run(Path(sys.argv[1]), Path(sys.argv[2]))
    else:
        result = summary(read(HERE / "native.json"))
    print(json.dumps(result, indent=2, sort_keys=True))
