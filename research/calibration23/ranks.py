"""Fixed-horizon forecast ranks. Conditional research diagnostics only."""

import hashlib
import json
import math
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "station"))
import calibration_plan as plan


def rank(values, slots):
    """All ties lose. A missing observation loses to every control."""
    if type(slots) is not int or not 2 <= slots <= plan.SLOTS:
        raise ValueError("Invalid number of phases")
    if values == []:
        return slots
    if (
        not isinstance(values, list)
        or len(values) != slots
        or not all(type(x) in (int, float) and math.isfinite(x) for x in values)
    ):
        raise ValueError("Incomplete or invalid matched score vector")
    if values[0] <= 0:
        return slots
    return sum(s >= values[0] for s in values)


def tail(ranks, slots):
    """Integer convolution of independent uniform ranks on 1..slots."""
    if not ranks or any(type(x) is not int or not 1 <= x <= slots for x in ranks):
        raise ValueError("Invalid rank")
    limit = sum(r - 1 for r in ranks)
    # Retain only coefficients through the observed total deficit.
    p = [1] + [0] * limit
    for _ in ranks:
        prev = p
        p = [0] * (limit + 1)
        running = 0
        for j in range(limit + 1):
            running += prev[j]
            if j >= slots:
                running -= prev[j - slots]
            p[j] = running
    return sum(p), slots ** len(ranks)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def lock(spec):
    """Freeze a single host, a single detector and every disjoint input block."""
    if not isinstance(spec["host"], str) or not spec["host"].strip():
        raise ValueError("Stable host ID required")
    for key in ("forecast_sha256", "detector_sha256"):
        if not re.fullmatch("[a-f0-9]{64}", spec[key]):
            raise ValueError("Missing forecast or detector digest")
    stars = spec["stars"]
    if type(stars) is not int or not 1 <= stars <= 10_000_000:
        raise ValueError("Survey family size required")
    slots = plan.phase_count(spec["period_days"], spec["duration_hours"])
    if slots < 2:
        raise ValueError("Overlapping control windows")
    blocks = spec["blocks"]
    if not isinstance(blocks, list) or not 10 <= len(blocks) <= 128:
        raise ValueError("Require 10 to 128 independent observation blocks")
    seen = set()
    for block in blocks:
        if not isinstance(block, list) or not block:
            raise ValueError("Supply every planned block's source product IDs")
        for product in block:
            if not isinstance(product, str) or not product.strip() or product in seen:
                raise ValueError("Missing or repeated source product")
            seen.add(product)
    record = dict(
        spec=spec,
        slots=slots,
        solver=digest(Path(__file__).read_bytes()),
        planner=digest(Path(plan.__file__).read_bytes()),
    )
    return digest(json.dumps(record, sort_keys=True, allow_nan=False).encode())


def score(spec, key, batch):
    if (
        lock(spec) != key
        or batch["seal"] != key
        or batch["forecast_sha256"] != spec["forecast_sha256"]
        or batch["detector_sha256"] != spec["detector_sha256"]
    ):
        raise ValueError("Changed protocol")
    slots = plan.phase_count(spec["period_days"], spec["duration_hours"])
    ranks = []
    seen = set()
    missing = 0
    for products, item in zip(spec["blocks"], batch["rows"], strict=True):
        if item["host"] != spec["host"] or products != item["products"]:
            raise ValueError("Changed or reordered visit")
        values = item["scores"]
        if values:
            if type(item["pairs"]) is not int or item["pairs"] < 2:
                raise ValueError("Insufficient common cycles")
            for sha in item["source_sha256"]:
                if not re.fullmatch("[a-f0-9]{64}", sha) or sha in seen:
                    raise ValueError("Missing or reused input digest")
                seen.add(sha)
            if len(item["source_sha256"]) != len(products):
                raise ValueError("Missing source product")
        else:
            missing += 1
        ranks.append(rank(values, slots))
    all_tail = tail(ranks, slots)
    robust = sorted(ranks)[1:]
    worst = tail(robust, slots)
    stars = spec["stars"]
    budget = 0.05 / (stars * math.fsum(1 / i for i in range(1, stars + 1)))
    return dict(
        seal=key,
        batch_sha256=digest(
            json.dumps(batch, sort_keys=True, allow_nan=False).encode()
        ),
        slots=slots,
        ranks=ranks,
        missing=missing,
        rank_tail_fraction=all_tail,
        drop_best_fraction=worst,
        field_budget=budget,
        min_blocks=plan.minimum_blocks(slots, budget),
        conditional_only=True,
        promoted=False,
    )


def single_visits(doc):
    """One diagnostic per host. Never count individual dips as independent visits."""
    ids = set()
    best = usable = 0
    ranks = []
    for row in doc["rows"]:
        if row["tic"] in ids:
            raise ValueError("Duplicate host")
        ids.add(row["tic"])
        slots = row["phase_count"]
        if row["scores"] and row["pairs"] < 2:
            raise ValueError("Insufficient common cycles")
        r = rank(row["scores"], slots)
        ranks.append([slots, r])
        usable += bool(row["scores"])
        best += r == 1
    return dict(
        hosts=len(ids),
        usable=usable,
        first=best,
        slots_and_rank=ranks,
        survey_tail=None,
        promoted=False,
    )


if __name__ == "__main__":

    def read(file):
        return json.loads(Path(file).read_bytes())

    cmd = sys.argv[1]
    if cmd == "seal":
        print(lock(read(sys.argv[2])))
    elif cmd == "score":
        print(
            json.dumps(
                score(read(sys.argv[2]), sys.argv[3], read(sys.argv[4])), indent=2
            )
        )
    elif cmd == "single":
        print(json.dumps(single_visits(read(sys.argv[2])), indent=2))
    else:
        raise SystemExit(
            "Use seal plan.json, score plan.json HASH batch.json or single results.json"
        )
