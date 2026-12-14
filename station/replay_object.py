"""Run with the extracted kit. Recompute the score from saved object-level measurements."""

import json
from pathlib import Path
from colour_objects import contrasts, rank


def replay():
    root = Path(__file__).parent
    data = json.loads((root / "record.json").read_text())
    obj = data["target"]
    bank = [
        (dict(id=i), json.loads((root / f"peers/{i}.json").read_bytes()))
        for i in data["bank"]
    ]
    for _, items in bank + [(None, [obj])]:
        for entry in items:
            if contrasts(entry) != entry["features"]:
                raise ValueError("Changed measurements")
    results, counts = rank([obj], bank)
    reasons = results[0]["reasons"] if results else []
    if reasons != data["expected"]:
        raise ValueError("Changed ranking")
    print(obj["key"], "reproduced", len(reasons), "exploratory flags")
    print(json.dumps(dict(reasons=reasons, counts=counts), indent=2))


if __name__ == "__main__":
    replay()
