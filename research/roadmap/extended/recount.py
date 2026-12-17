"""Public recount of the 22 already selected cases. Uses no network or catalogue IDs."""

import json
from collections import Counter
from pathlib import Path


def summarize(doc):
    rows = doc["rows"]
    counts = Counter()
    detail = {}
    for index, r in enumerate(rows, 1):
        counts["early_events"] += r["early"]
        counts["late_events"] += r["late"]
        counts["legacy_" + r["vetting"]] += 1
        test = r["intervening"]
        if not test or not test["late"]:
            counts["coverage_missing"] += 1
        elif (
            test["train"][1] >= 6
            and test["late"][1] >= 3
            and test["train"][2]
            and test["late"][2]
        ):
            counts["repeat"] += 1
            controls = test["controls"]
            if None in controls:
                counts["control_missing"] += 1
            elif test["late"][1] <= max(controls):
                counts["shift_competes"] += 1
            elif r["eb"]:
                counts["catalogue_binary"] += 1
            elif r["koi"]:
                counts["other_koi_false_positive"] += 1
            else:
                counts["other_repeat"] += 1
        else:
            counts["weak_or_reversed"] += 1
        if "follow" not in r:
            continue
        study = r["follow"]
        observations = study["observed"]
        counts["pixel_pairs"] += len(observations)
        counts["both_dim"] += sum(o["pdc"] and o["sap"] for o in observations)
        detail[index] = {
            "late": r["late"],
            "events": r["early"] + r["late"],
            "pairs": len(observations),
            "cosine": [
                min(o["pixel_cosine"] for o in observations),
                max(o["pixel_cosine"] for o in observations),
            ],
            "largest_background_power": study["max_power"],
        }
    return {"stars": len(rows), "counts": dict(counts), "further_checks": detail}


if __name__ == "__main__":
    doc = json.loads(Path(__file__).with_name("votes.json").read_bytes())
    print(json.dumps(summarize(doc), sort_keys=True, indent=2))
