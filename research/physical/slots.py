"""Release anonymous review outcomes from the retired trials, including timing changes."""

import argparse
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run
import evaluate

ARMS = ("K", "selective", "K_physics", "physics", "refined", "expanded", "both")


def slots(group, raw, seed):
    seal = run.commitments()
    run.require(
        run.digest(seed) == seal[group + "-seed"]
        and run.digest(raw) == seal[group + "-forecasts"],
        "changed trial",
    )
    rows = json.loads(raw, object_pairs_hook=run.pop.base.distinct)
    run.require(len(rows) == run.pop.HOSTS[group], "host count")
    for first in range(0, len(rows), 4):
        hosts = []
        for i in range(first, first + 4):
            key, bank, label, _, _ = run.pop.draw(seed, i)
            run.require(key == rows[i][0], "host order")
            scores = rows[i][1]["scores"]
            if scores["physics"]:
                p, rank = scores["physics"]
                original = [
                    v
                    for v in bank
                    for drift in run.detect.clocks.DRIFTS
                    if v * (1 + drift / 1400) == p
                ]
                run.require(len(original) == 1, "ambiguous originating proposal")
                scores["nominal"] = [original[0], rank]
            hosts.append((key, label, scores))

        def winner(arm, clock):
            offers = [
                (-s[arm][1], name, evaluate.error_type(y, s[clock][0]))
                for name, y, s in hosts
                if s[arm]
            ]
            return min(offers)[2] if offers else "empty"

        yield [
            group,
            first // 4 + 1,
            *(winner(a, a) for a in ARMS),
            winner("K", "refined"),
            winner("selective", "refined"),
            winner("physics", "nominal"),
        ]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("group", choices=["simulation", "archive"])
    p.add_argument(
        "--file",
        type=Path,
        help="Optional sealed forecast file instead of regenerating",
    )
    p.add_argument("--root", type=Path)
    p.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = p.parse_args()
    group = args.group
    seed = bytes.fromhex(json.loads((HERE / "retired.json").read_bytes())[group])
    raw = (
        args.file.read_bytes()
        if args.file
        else run.encode(run.predict(seed, group, args.root, args.workers))
    )
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "group",
            "queue",
            *ARMS,
            "exploratory_K_refined",
            "exploratory_selective_refined",
            "exploratory_nominal",
        ]
    )
    out.writerows(slots(group, raw, seed))
