"""Reconcile the two earlier opposite-side tests by the same donor family."""

import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCES = [
    "1727caf534cd7292e13e213c31b301181ef486232fa19dc0442b65cb5c93f2cf",
    "6ae026404f76804de426c8b0ee8b98f79d9c87e5b4cf9191ebe3c0570a07c316",
]


def private_inputs(folder):
    frames = []
    for q, h in enumerate(SOURCES, 2):
        raw = (folder / f"q{q}.json").read_bytes()
        if hashlib.sha256(raw).hexdigest() != h:
            raise ValueError("wrong detector receipt")
        rows = json.loads(raw)["records"]
        table = {r["kic"]: r for r in rows}
        if len(table) != len(rows) or len(table) != 12:
            raise ValueError("invalid donor set")
        frames.append(table)
    if frames[0].keys() != frames[1].keys():
        raise ValueError("different families")

    def extract(r, method):
        if method not in r:
            return None
        row = r[method]
        scenes = row["scenes"]
        return [
            [scenes[name]["rank"], scenes[name]["slope"]]
            for name in ("standard", "reversed")
        ] + [[p["retained"] for p in row["preservation"]]]

    return {
        m: [[extract(frame[k], m) for frame in frames] for k in frames[0]]
        for m in ("spatial", "protected")
    }


def evaluate(data):
    for method, rows in data.items():
        out = Counter()
        for pair in rows:
            flags = []
            for q, trial in enumerate(pair, 2):
                if trial is None:
                    continue
                (rank1, s1), (rank2, s2), fraction = trial
                if len(fraction) != 8:
                    raise ValueError("incomplete preservation run")
                success = rank1 == rank2 == 1 and s1 > 0 and s2 < 0
                safe = max(abs(f - 1) for f in fraction) <= 0.10
                flags.append((success, safe))
                out[f"Q{q}_eligible"] += 1
                out[f"Q{q}_distorted"] += int(not safe)
            if len(flags) == 2:
                response = all(x for x, y in flags)
                preserved = all(y for x, y in flags)
                out["common"] += 1
                out["both_signs"] += int(response)
                out["preserved"] += int(preserved)
                out["joint"] += int(response and preserved)
        print(method, dict(sorted(out.items())))


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(private_inputs(Path(sys.argv[1])), indent=2))
    else:
        evaluate(json.loads((ROOT / "preservation.json").read_bytes()))
