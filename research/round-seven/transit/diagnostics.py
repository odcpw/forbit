"""Post-reveal description of the control alerts. Does not rescore any scene."""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import load, require
from outcome import digest, evaluate

ROLES = ("single", "untouched", "binary")


def ratios(clocks, period):
    multiples = [0.5, 1, 2]
    # The planted primary is shared by single and binary. Either proposal
    # may be the correct clock. Count each alert in just one category.
    values = [
        next((k for k in multiples if abs(p / (k * period) - 1) <= 0.001), None)
        for p, _, _ in clocks
    ]
    if 1 in values:
        if 0.5 in values:
            return "primary_and_half"
        if 2 in values:
            return "primary_and_double"
        return "primary_with_other"
    return "neither_at_primary"


def breakdown(folder):
    require(evaluate(HERE) == load(HERE / "result.json"), "invalid public record")
    private = load(folder / "predictions.json") if folder else None
    added = Counter()
    removed = 0
    ratios_by_role = {k: Counter() for k in ("single", "binary")}
    for line in (HERE / "pairs.jsonl").read_text().splitlines():
        (_, _, truth, tags), packet = json.loads(line)
        roles = [
            [
                k
                for k, (bits, _) in zip(ROLES, packet[1:], strict=True)
                if bits[i] == "1"
            ]
            for i in range(2)
        ]
        if roles[1] and not roles[0]:
            added["+".join(roles[1])] += 1
        if roles[0] and not roles[1]:
            removed += 1
        if private is None:
            continue
        for j in (1, 3):
            bits, commitment = packet[j]
            prediction = private[tags[j]]
            clocks = prediction["clocks"]
            require(
                bits == prediction["votes"] and digest(clocks) == commitment,
                "control prediction drift",
            )
            if bits[1] == "1":
                require(len(clocks) == 2, "missing control predictions")
                ratios_by_role[ROLES[j - 1]][ratios(clocks, truth[0][0])] += 1
    out = {"new_control_hosts": added, "removed_control_hosts": removed}
    if private is not None:
        out["guarded_periods"] = ratios_by_role
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--anonymous", type=Path)
    args = parser.parse_args()
    print(json.dumps(breakdown(args.anonymous), indent=2, sort_keys=True))
