"""Verify archived scores against retained local products without downloading or scoring a new cohort."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import reserve as study
from reserve import HERE, load, require, tr


def replay(folder):
    study.recount()
    forecasts = load(HERE / "forecasts.json")
    results = load(HERE / "results.json")
    require(
        forecasts["protocol"] == study.protocol(),
        "use the recorded software environment",
    )
    counts = [0, 0]
    digests = set()
    for row, a, b in zip(
        study.targets(), forecasts["rows"], results["rows"], strict=True
    ):
        for i, rec in enumerate((a, b)):
            raw = folder / "fits" / rec["product"]
            if "sha256" not in rec:
                require(
                    not raw.exists() and not rec.get("clock") and not rec.get("scores"),
                    "unexpected product",
                )
                continue
            digest = tr.digest(raw)
            require(
                digest == rec["sha256"] and digest not in digests,
                "changed or reused observation",
            )
            digests.add(digest)
            counts[i] += 1
            visit = tr.native_flux(raw, row["sectors"][i], row["tic"])
            if visit is None:
                require(rec["status"] == "insufficient data", "coverage changed")
            elif i == 0:
                require(study.forecast(visit, row) == a["clock"], "prediction changed")
            else:
                result = study.observe(visit, row, a["clock"])
                require(
                    all(b[k] == v for k, v in result.items()), "held-out result changed"
                )
    print("Verified", counts[0], "training and", counts[1], "withheld TESS products")


if __name__ == "__main__":
    replay(Path(sys.argv[1]))
