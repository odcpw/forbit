"""One post-seal operator join, then a recount from anonymous rows."""

import argparse
import json
import math
import sys
from functools import cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [
    str(ROOT),
    str(ROOT.parent / "uncertainty"),
    str(ROOT.parent / "rivals"),
    str(ROOT.parent / "lattice"),
    str(ROOT.parent / "competing"),
]
import assess
import compare
import decision
import pairs
from trial import LOCK, bind, scope, settings

PUBLIC = ROOT / "votes.jsonl"


def annotate_pairs(work, original):
    import diagnosis
    import ratio

    @cache
    def index():
        tasks = bind.read(work / "packet/tasks.json")
        return sorted(tasks), tasks

    def annotate(p, tie, present, a, arm):
        t = original(p, tie, present, a, arm)
        name = a.get("group", "").split("/")[0]
        if p is None or name not in pairs.PAIRS:
            return t
        period = a["p"]
        low, high = p["span"]
        endpoints = [
            math.ceil((low - a["h"]) / period),
            math.floor((high - a["h"]) / period),
        ]
        for j, check in t["checks"].items():
            trial = p["refits"][int(j)]
            ok = (
                abs(trial["period"] / period - 1) <= 0.0002 and check.get("n") == a["n"]
            )
            t["match"][j]["aligned"] = ok and all(
                abs(
                    math.remainder(
                        a["h"] + i * period - trial["epoch"], trial["period"]
                    )
                )
                <= a["width"] / 2
                for i in endpoints
            )
        if name in ("twins", "shoulder"):
            # This labelled diagnostic is never used by a policy. It measures
            # the ability of the shape test in isolation from period recovery.
            tokens, tasks = index()
            args = diagnosis.series(work, tokens[tie], tasks)
            clock = {"period": period, "epoch": a["h"], "duration": a["width"]}
            info = ratio.assess(*args, clock, {"n": 2}, {})
            t["match"][str(t["pick"][1])]["supplied"] = {
                k: info[k] for k in ("covered", "resolved")
            }
        return t

    return annotate


def run(work=None):
    with (
        scope(),
        settings(assess, HERE=ROOT, LOCK=LOCK, PUBLIC=PUBLIC, CHALLENGES=pairs.ALL),
        settings(compare, summarize=decision.summarize),
    ):
        if work is not None:
            if PUBLIC.exists() or (ROOT / "join.json").exists():
                raise ValueError("already revealed")
            with settings(assess, annotate=annotate_pairs(work, assess.annotate)):
                assess.reveal(work.resolve())
            bind.write(ROOT / "join.json", assess.join())
        if bind.read(ROOT / "join.json") != assess.join():
            raise ValueError("changed join")
        with PUBLIC.open() as f:
            return assess.tally([json.loads(line) for line in f])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reveal", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.reveal), indent=2, sort_keys=True, allow_nan=False))
