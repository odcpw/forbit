"""05/17. Open a committed prediction set once, or recount anonymous decisions."""

import argparse
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prepare import HERE, commitment, digest, load, require, write


def vote(fit, p):
    if fit is None:
        return None
    record = {
        k: round(fit[k], 6) for k in ("margin", "gap", "clean", "secondary", "gain")
    }
    if p is not None:
        ratio = fit["period"] / p
        record.update(
            hit=abs(ratio - 1) <= 0.01,
            half=abs(ratio / 0.5 - 1) <= 0.01,
            twice=abs(ratio / 2 - 1) <= 0.01,
            available=any(abs(q / p - 1) <= 0.01 for q in fit["bank"]),
        )
    return record


def reveal(w):
    seal = load(HERE / "seal.json")
    receipt = seal["receipt"]
    require(
        load(HERE / "lock.json") == commitment(w)
        and digest(HERE / "lock.json") == receipt["lock"]
        and digest(w / "predictions.json") == seal["predictions"]
        and digest(w / "answers.json") == receipt["answers"]
        and digest(w / "receipts.json") == receipt["receipts"]
        and digest(w / "packet" / "tasks.json") == receipt["tasks"],
        "changed study",
    )
    labels = {r["key"]: r for r in load(w / "labels.json")}
    preds = load(w / "predictions.json")
    require(preds.keys() == load(w / "packet" / "tasks.json").keys(), "coverage")
    rows = []
    for row, answer in zip(
        load(w / "plan.json")["rows"], load(w / "answers.json"), strict=True
    ):
        host, sector, p, tokens = answer
        require(
            host == row[0] and sector == row[2] and len(tokens) == (3 if row[1] else 1),
            "identity",
        )
        block = (sector - 1) // 4
        if row[1]:
            require(
                p is not None or all(preds[k] is None for k in tokens),
                "missing injection",
            )
            v = [vote(preds.pop(k), p if i else None) for i, k in enumerate(tokens)]
            rows.append(
                dict(
                    block=block,
                    group="controls",
                    long=p is not None and p >= 5,
                    votes=v,
                )
            )
        else:
            r = labels[host]
            group = "cu7" if r["cu7"] else "short" if r["short"] else "main"
            p = r["period"]
            rows.append(
                dict(
                    block=block,
                    group=group,
                    long=p >= 5,
                    kind=r["kind"],
                    corroborated=r["corroborated"],
                    fit=vote(preds.pop(tokens[0]), p),
                )
            )
    require(not preds, "unused decisions")
    return rows


def strong(r):
    return r is not None and r["margin"] >= 25


def flagged(r):
    return r is not None and r["gain"] >= 25 and r["secondary"] >= 25


def assess(votes):
    observed = [v for v in votes if v is not None]
    result = dict(
        enrolled=len(votes),
        measured=len(observed),
        strong=sum(map(strong, observed)),
        secondary=sum(map(flagged, observed)),
    )
    if observed and "hit" in observed[0]:
        result.update(
            {
                k: sum(r[k] for r in observed)
                for k in ("hit", "available", "twice", "half")
            }
        )
        for tag, threshold in (("all", None), ("clean", "clean"), ("robust", "gap")):
            sel = [
                r
                for r in observed
                if strong(r) and (threshold is None or r[threshold] >= 5)
            ]
            result[tag] = [len(sel), sum(not r["hit"] for r in sel)]
    return result


def compare(sample):
    # Same quarter budget per difficulty / time stratum. Missing is never a success.
    cells = defaultdict(list)
    for i, r in enumerate(sample):
        if r["fit"] is not None:
            cells[r["block"], r["long"]].append((i, r["fit"]))

    def order(x, guard):
        i, v = x
        rank = min(v["margin"], v["gap"] ** 2) if guard else v["margin"]
        return -rank, -v["margin"], i

    counts = Counter()
    diffs = defaultdict(int)
    for (block, long), members in sorted(cells.items()):
        n = (len(members) + 3) // 4
        choices = [
            dict(sorted(members, key=lambda x: order(x, g))[:n]) for g in [False, True]
        ]
        errors = [sum(not v["hit"] for v in side.values()) for side in choices]
        counts.update(
            dict(
                decisions=n,
                baseline_wrong=errors[0],
                guarded_wrong=errors[1],
                changed=len(choices[0].keys() - choices[1].keys()),
            )
        )
        diffs[block] += errors[0] - errors[1]
    # Sign test on net change in each non-tied four-sector group.
    wins = sum(n > 0 for n in diffs.values())
    losses = sum(n < 0 for n in diffs.values())
    n = wins + losses
    tail = sum(math.comb(n, j) for j in range(wins, n + 1)) / 2**n
    return dict(
        counts,
        groups=len(diffs),
        wins=wins,
        losses=losses,
        one_sided=tail,
        worst_without_one=sum(diffs.values()) - max(diffs.values(), default=0),
    )


def report(rows):
    controls = [r["votes"] for r in rows if r["group"] == "controls"]
    by_class = {
        k: [r for r in rows if r["group"] == k] for k in ("main", "short", "cu7")
    }
    result = {}
    for k, group in by_class.items():
        result[k] = dict(assess([r["fit"] for r in group]), comparison=compare(group))
    main = by_class["main"]
    for key, sub in [
        ("at_least_five", [r for r in main if r["long"]]),
        ("under_five", [r for r in main if not r["long"]]),
        ("SB2", [r for r in main if r["kind"] == "SB2"]),
        ("SB9", [r for r in main if r["corroborated"]]),
    ]:
        result[key] = dict(assess([r["fit"] for r in sub]), comparison=compare(sub))
    for i, k in enumerate(("base", "single", "double")):
        result[k] = assess([r[i] for r in controls])
        if i:
            result[k]["comparison"] = compare(
                [
                    {"block": r["block"], "long": r["long"], "fit": r["votes"][i]}
                    for r in rows
                    if r["group"] == "controls"
                ]
            )
    complete = [row for row in controls if all(v is not None for v in row)]
    result["paired_flags"] = dict(
        Counter("".join("1" if flagged(v) else "0" for v in row) for row in complete)
    )
    result["incomplete_triplets"] = len(controls) - len(complete)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--reveal", type=Path)
    args = p.parse_args()
    if args.reveal:
        write(HERE / "votes.json", reveal(args.reveal))
    print(
        json.dumps(
            report(load(HERE / "votes.json")), indent=2, sort_keys=True, allow_nan=False
        )
    )
