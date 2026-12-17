"""Post-reveal checks only. The original decision is in evaluate.py."""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from evaluate import ARMS, CAP, POLICIES, PUBLIC, STRESS, calls, correct, result
from freeze import LOCK, check, read, sha

SCORES = HERE / "scores.jsonl"


def extract(source):
    if sha(source) != read(HERE / "seal.json")["forecasts.json"]:
        raise ValueError("wrong forecast file")
    with SCORES.open("x") as out:
        for _, p in sorted(read(source).items()):
            data = None if not p else [[x["snr"] for x in p["refits"]], p["scores"]]
            print(json.dumps(data, allow_nan=False, separators=(",", ":")), file=out)


def choices(rows):
    tracks = [
        t
        for row in rows
        for t in (row["arms"].values() if "arms" in row else [row["track"]])
    ]
    changes = 0
    measured = 0
    with SCORES.open() as f:
        for i, (t, line) in enumerate(
            zip(sorted(tracks, key=lambda t: t["tie"]), f, strict=True)
        ):
            data = json.loads(line)
            if i != t["tie"] or (data is None) != ("pick" not in t):
                raise ValueError("missing or misordered scores")
            if data is None:
                continue
            snr, scores = data
            baseline = snr.index(max(snr))
            viable = [j for j, s in enumerate(scores) if s is not None]
            selected = baseline
            if viable:
                high = max(scores[j] for j in viable)
                if high >= 3 and scores.count(high) == 1:
                    selected = scores.index(high)
            if (
                len(snr) != 6
                or len(scores) != 6
                or viable != t["eligible"]
                or [baseline, selected] != t["pick"]
            ):
                raise ValueError("decision not reproducible")
            measured += 1
            changes += baseline != selected
    return {
        "measured": measured,
        "switches": changes,
        "period_trials": sum(t.get("trials", 0) for t in tracks),
    }


def reviews(rows, cap, equalize):
    selected = [set(), set()]
    for j in range(len(ARMS)):
        lists = [[], []]
        for k, r in enumerate(rows):
            arm = ARMS[(j + r["rotation"]) % len(ARMS)]
            t = r["arms"][arm]
            for m, candidates in enumerate(lists):
                if calls(t, m):
                    candidates.append((-result(t, m)["margin"], t["tie"], k, arm))
        limit = min(cap, *map(len, lists)) if equalize else cap
        for i, candidates in enumerate(lists):
            selected[i].update((k, a) for _, _, k, a in sorted(candidates)[:limit])
    out = {}
    faint = []
    for m, group in enumerate(selected):
        counts = Counter()
        wrong = set()
        hits = set()
        for k, a in group:
            if a in ("faint", "strong") and correct(rows[k], a, m):
                counts[a] += 1
                if a == "faint":
                    hits.add(k)
            elif a in ("offset", "untouched"):
                counts["ambiguous"] += 1
            else:
                counts["off_target"] += 1
                wrong.add(k)
        faint.append(hits)
        out[POLICIES[m]] = {
            **counts,
            "distinct_off_target_hosts": len(wrong),
            "used": len(group),
        }
    out["faint_in"] = len(faint[1] - faint[0])
    out["faint_out"] = len(faint[0] - faint[1])
    return out


def audit():
    check()
    seal = read(HERE / "seal.json")
    if (
        sha(HERE / "cost.json") != seal["cost.json"]
        or sha(HERE / "receipt.json") != seal["receipt.json"]
        or sha(LOCK) != read(HERE / "receipt.json")["lock"]
    ):
        raise ValueError("cost, receipt or analysis differs from sealed study")
    with PUBLIC.open() as f:
        votes = [json.loads(line) for line in f]
    rows = [r for r in votes if "arms" in r]
    gains = [
        r["arms"]["faint"]
        for r in rows
        if correct(r, "faint", 1) and not correct(r, "faint", 0)
    ]
    return {
        "choices": choices(votes),
        "gains_from_other_multiple": sum(t["pick"][0] in t["multiple"] for t in gains),
        "primary": reviews(rows, CAP, False),
        "stress": reviews(rows, STRESS, False),
        "matched_volume_exploratory": reviews(rows, CAP, True),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--extract", type=Path)
    args = parser.parse_args()
    if args.extract:
        extract(args.extract)
    print(json.dumps(audit(), indent=2, sort_keys=True))
