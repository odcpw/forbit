"""Recount simultaneous, host-level bounds. Export only aggregated null counts."""

import argparse
import json
import math
import sqlite3
from collections import Counter
from hashlib import sha256
from pathlib import Path

FAMILIES = ("shift", "block")
RANGES = ([0.7, 60], [60, 300])


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, allow_nan=False).encode()).hexdigest()


def export(folder):
    import numpy as np

    status = json.loads((folder / "status.json").read_bytes())
    version = status["version"]
    db = sqlite3.connect(
        (folder / (version + ".sqlite")).resolve().as_uri() + "?mode=ro", uri=True
    )
    try:
        records = db.execute(
            "select cohort,held,kic,sha256,digest from runs order by kic"
        ).fetchall()
    finally:
        db.close()
    tests = status["model_checks"]
    splits, samples = {}, {}
    hits = Counter()
    for group, held, kic, source, key in records:
        stats = splits.setdefault(group, {"train": 0, "held": 0, "skipped": 0})
        if key is None:
            stats["skipped"] += 1
            continue
        doc = json.loads((folder / (key + ".json")).read_bytes())
        result = doc["result"]
        if (
            digest(doc) != key
            or digest(doc["source"]) != version
            or result["input"] != source
            or str(result["kic"]) != str(kic)
            or doc["cohort"] != group
            or doc["held"] != bool(held)
        ):
            raise ValueError("Unmatched source")
        stats["held" if held else "train"] += 1
        scores = np.array(result["maxima"])
        if scores.shape != (64, 2, 2) or not np.isfinite(scores).all():
            raise ValueError("Unexpected scores")
        samples.setdefault((group, held), []).append(scores)
        audits = result["audits"]
        random = [a for a in audits if a["index"] == 0]
        if sorted(a["family"] for a in random) != sorted(FAMILIES) or any(
            a["random"] != (a["index"] == 0) for a in audits
        ):
            raise ValueError("Audit sampling")

        def passes(a):
            return any(not b["flags"] for b in a["branches"].values())

        hits["random"] += len(random)
        hits["random_hits"] += sum(map(passes, random))
        hits["held_with_hits"] += int(held and any(map(passes, random)))
        hits["refits"] += len(audits)
        hits["targeted_hits"] += sum(passes(a) for a in audits if not a["random"])
    if (
        any(hits[k] != status[k] for k in ("refits", "random_hits"))
        or hits["random"] != status["random_audits"]
    ):
        raise ValueError("Inconsistent audit totals")
    cells = []
    for check in tests:
        group = check["cohort"]
        j = FAMILIES.index(check["family"])
        k = RANGES.index(check["period_days"])
        train, test = (np.array(samples[group, i])[:, :, j, k] for i in (0, 1))
        checkpoint = np.quantile(train, 0.99)
        count = (test > checkpoint).sum(axis=1)
        x = count / 64
        rng = np.random.default_rng(8945)
        boot = np.quantile(rng.choice(x, (2000, len(x))).mean(axis=1), [0.025, 0.975])
        if (
            checkpoint != check["checkpoint"]
            or x.mean() != check["observed"]
            or not np.array_equal(boot, check["interval"])
            or len(train) != check["training_hosts"]
            or len(test) != check["held_out_hosts"]
        ):
            raise ValueError("Original checkpoint or resampling differs")
        cells.append(
            dict(
                **check,
                histogram={
                    str(k): v for k, v in sorted(Counter(count.tolist()).items())
                },
            )
        )
    return {"version": version, "hosts": splits, "audits": dict(hits), "cells": cells}


def bounds(x, n, m):
    # At x=0 or 1 the absent term vanishes. Never evaluate a log at a boundary.
    target = math.log(2 * m / 0.05) / n

    def endpoint(p):
        inside = x
        for _ in range(64):
            mid = (p + inside) / 2
            if mid in (p, inside):
                break
            kl = x * math.log(x / mid) if x else 0.0
            if x != 1:
                kl += (1 - x) * (math.log1p(-x) - math.log1p(-mid))
            if kl > target:
                p = mid
            else:
                inside = mid
        return p

    return endpoint(0.0), endpoint(1.0)


def thinning(histogram, draws):
    """Expected hosts with any crossing in a uniform subset of recorded draws."""
    return math.fsum(
        n * (1 - math.comb(64 - k, draws) / math.comb(64, draws))
        for k, n in histogram.items()
    )


def audit(data):
    groups = data["hosts"]
    held = sum(g["held"] for g in groups.values())
    n = held + sum(g["train"] for g in groups.values())
    expected = {
        (name, f, tuple(r))
        for name, g in groups.items()
        if g["train"] >= 100 and g["held"] >= 40
        for f in FAMILIES
        for r in RANGES
    }
    m = len(expected)
    rows = []
    for c in data["cells"]:
        name = c["cohort"]
        expected.remove((name, c["family"], tuple(c["period_days"])))
        h = {int(k): v for k, v in c["histogram"].items()}
        nn = sum(h.values())
        x = sum(k * v for k, v in h.items()) / (64 * nn)
        if (
            not all(0 <= k <= 64 and v > 0 for k, v in h.items())
            or nn != groups[name]["held"]
            or c["held_out_hosts"] != nn
            or c["training_hosts"] != groups[name]["train"]
            or x != c["observed"]
        ):
            raise ValueError("Invalid histogram or count")
        lo, hi = bounds(x, nn, m)
        a, b = c["interval"]
        pred = c["prediction"]
        if (a <= pred <= b) != (c["state"] == "Inside interval"):
            raise ValueError("Invalid bootstrap state")
        rows.append(
            {
                "cohort": name,
                "family": c["family"],
                "days": c["period_days"],
                "held": nn,
                "active": nn - h.get(0, 0),
                "crossings": sum(k * v for k, v in h.items()),
                "expected_active": {
                    str(d): thinning(h, d) for d in (1, 4, 8, 16, 32, 64)
                },
                "observed": x,
                "predicted": pred,
                "bootstrap": [a, b],
                "bounds": [lo, hi],
                "outside_bootstrap": not a <= pred <= b,
                "outside_bounds": not lo <= pred <= hi,
            }
        )
    if expected or 2 * n != data["audits"]["random"]:
        raise ValueError("Missing cells or audits")
    return {
        "hosts": n,
        "expected_active_cells": {
            str(d): math.fsum(r["expected_active"][str(d)] for r in rows)
            for d in (1, 4, 8, 16, 32, 64)
        },
        "controls": 128 * n,
        "held": held,
        "held_random_upper95": 1 - 0.05 ** (1 / held)
        if not data["audits"]["held_with_hits"]
        else None,
        "outside_bootstrap": sum(r["outside_bootstrap"] for r in rows),
        "outside_bounds": sum(r["outside_bounds"] for r in rows),
        "cells": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--station", type=Path, help="export from private null-search directory"
    )
    args = parser.parse_args()
    data = (
        export(args.station)
        if args.station
        else audit(
            json.loads(Path(__file__).with_name("calibration.json").read_bytes())
        )
    )
    print(json.dumps(data, sort_keys=True, indent=2, allow_nan=False))
