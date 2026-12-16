"""Recount the public conditional review. Missing and incomplete are separate outcomes."""

import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rows_by_type(rows):
    result = {}
    expected = json.loads((HERE / "lock.json").read_bytes())["eligible"]
    enrolled = Counter(r["class"] for r in rows)
    if enrolled != {g: min(n, 48) for g, n in expected.items()}:
        raise ValueError("inconsistent enrollment")
    for r in rows:
        g, occ = r["class"], r["geometry"]
        if (g == "planet") != (occ == "planet") or r["late_events"] < 1:
            raise ValueError("invalid exposure")
        state = r["state"]
        if state not in ("missing", "disagreement", "incomplete", "flagged", "clear"):
            raise ValueError("unexpected outcome")
        flagged = r.get("aperture", False) or r.get("secondary", False)
        if (state == "flagged") != flagged or ("twin_flag" in r) != (
            g == "binary" and r.get("secondary", False)
        ):
            raise ValueError("flags do not reconcile")
        for label in {
            g,
            g + "/" + occ,
            g + ("/one" if r["late_events"] == 1 else "/multiple"),
        }:
            c = result.setdefault(label, Counter())
            c["total"] += 1
            c[state] += 1
            for key in ("secondary", "aperture", "twin_flag"):
                c[key] += int(r.get(key, False))
    return result


if __name__ == "__main__":
    print(
        json.dumps(
            rows_by_type(json.loads((HERE / "votes.json").read_bytes())),
            indent=2,
            sort_keys=True,
        )
    )
