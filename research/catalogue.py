"""Positive controls from the earlier development archive. No new synthetic data."""

import json
import time
from pathlib import Path

import gpu
import science
import screen
from common import RAW, sha
from filtering import transform
from trial import PERIOD_TOLERANCE, gtls_search


def check(k, known, digest):
    targets = [
        p for p in known if p["status"] == "CONFIRMED" and 0.7 < p["period"] < 60
    ]
    if not targets:
        return
    main = max(targets, key=lambda p: p["ppm"] * (p["hours"] / p["period"]) ** 0.5)
    path = RAW / digest
    assert sha(path) == digest
    a = screen.unpack(k, path.read_bytes()[: screen.LIMIT])[0]
    a = science.subtract(a, [p for p in known if p != main])[0]
    early = a[:, a[4] <= 11]
    for method in ("station", "filtered", "gtls"):
        if method == "gtls":
            peaks = gtls_search(early)[0]
        else:
            peaks = gpu.survey(early if method == "station" else transform(early))[0]
        fit = screen.evaluate(a, peaks, polish=True)
        error = abs(fit["period"] / main["period"] - 1)
        yield dict(
            method=method,
            kic=k,
            truth=main,
            peaks=peaks,
            fit=fit,
            recovered=not fit["flags"] and error < PERIOD_TOLERANCE,
            error_ppm=error * 1e6,
        )
        time.sleep(0.4)


if __name__ == "__main__":
    for k, group, known, digest in json.loads(
        Path("catalogue-inputs.json").read_text()
    ):
        for result in check(k, known, digest):
            print(json.dumps(result, allow_nan=False), flush=True)
