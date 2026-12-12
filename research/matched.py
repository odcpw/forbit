"""Paired sensitivity check. Apply identical proposal filtering ahead of GTLS."""

import json
import time
from pathlib import Path
import trial
from filtering import transform


def filtered_gtls(train):
    start = time.perf_counter()
    cleaned = transform(train)
    dt = time.perf_counter() - start
    peaks, seconds, count = gtls_original(cleaned)
    return peaks, seconds + dt, count


if __name__ == "__main__":
    gtls_original = trial.gtls_search
    trial.gtls_search = filtered_gtls
    path = Path("matched-injected.jsonl")
    rows = json.loads(Path("targets.json").read_text())
    previous = (
        [json.loads(line) for line in path.read_text().splitlines()]
        if path.exists()
        else []
    )
    assert [x["kic"] for x in previous] == [r["kic"] for r in rows[: len(previous)]]
    with path.open("a") as out:
        for i, row in enumerate(rows[len(previous) :], len(previous)):
            result = trial.evaluate(row, i, "gtls", "injected")
            result["method"] = "matched"
            print(json.dumps(result, allow_nan=False), file=out, flush=True)
            print(i + 1, result["search_s"], flush=True)
            time.sleep(0.4)
