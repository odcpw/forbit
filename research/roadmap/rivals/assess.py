"""Open the sealed operator records once. Recount anonymous results thereafter."""

import argparse
import json
import sys
from contextlib import redirect_stdout
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "lattice")]
import bind
import cards
import compare
import recount
from bind import LOCK, check, enroll, read, roster, sha, write
from challenges import CHALLENGES
from score_rivals import forecast_digest

PUBLIC = HERE / "votes.jsonl"


def annotate(p, tie, present, a, arm):
    t = recount.annotate(p, tie, present, a, arm)
    if p is not None:
        t["rivals"] = p["rivals"]
        if arm == "untouched" and "group" in a:
            # The assigned periods are short, not the detection clock.
            t["match"] = {}
            for j, v in t["checks"].items():
                step = p["refits"][int(j)]["period"] / v["n"] if "n" in v else 0.0
                t["match"][j] = {
                    k: abs(step / a[k] - 1) <= 0.0002
                    for k in ("first", "second")
                    if k in a
                }
    return t


def reveal(work):
    with redirect_stdout(sys.stderr):
        if check() != bind.intake(work):
            raise ValueError("intake changed")
    receipt = read(HERE / "receipt.json")
    if bind.receipt(work) != receipt or sha(work / "packet/receipt.json") != sha(
        HERE / "receipt.json"
    ):
        raise ValueError("invalid packet receipt")
    predictions = read(work / "forecasts.json")
    tasks = read(work / "packet/tasks.json")
    if predictions.keys() != tasks.keys():
        raise ValueError("forecast membership")
    seal = {k: sha(work / k) for k in ("forecasts.json", "cost.json")}
    seal.update(
        {
            "receipt.json": sha(HERE / "receipt.json"),
            "cards": forecast_digest(predictions, tasks),
        }
    )
    if seal != read(HERE / "seal.json"):
        raise ValueError("broken seal")
    ranks = {k: i for i, k in enumerate(sorted(tasks))}

    def one(k, a, arm):
        return annotate(predictions.pop(k), ranks[k], tasks[k] is not None, a, arm)

    selected = roster("verify", work)
    seed = (work / "seed").read_bytes()
    order = sorted(selected, key=lambda k: enroll.key(seed, "queue/" + k))
    rows = []
    extra = bind.groups(work)
    for i, (k, a) in enumerate(zip(selected, read(work / "answers.json"), strict=True)):
        tokens = {arm: enroll.key(seed, f"token/{arm}/{k}") for arm in compare.ARMS}
        if a["tokens"] != tokens or a["rotation"] != order.index(k) % len(compare.ARMS):
            raise ValueError("wrong assignment")
        if any(
            extra[enroll.key(seed, f"token/{arm}/{k}")]["group"] != f"{arm}/{i}"
            for arm in CHALLENGES
        ):
            raise ValueError("wrong alternative")
        lo, hi = compare.BANDS[i % 4]
        if not lo <= a["n"] <= hi or a["timing"] != (i // 4) % 2:
            raise ValueError("wrong stratum")
        rows.append(
            {
                "n": a["n"],
                "timing": a["timing"],
                "rotation": a["rotation"],
                "arms": {arm: one(tokens[arm], a, arm) for arm in compare.ARMS},
            }
        )
    for k, a in sorted(extra.items()):
        arm = "untouched" if "/" in a["group"] else "reference"
        rows.append({"group": a["group"], "track": one(k, a, arm)})
    if predictions:
        raise ValueError("unused forecasts")
    tally(rows)
    with PUBLIC.open("x") as f:
        for row in rows:
            print(
                json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False),
                file=f,
            )


def tally(rows):
    lock = check()
    receipt, seal = read(HERE / "receipt.json"), read(HERE / "seal.json")
    if receipt["lock"] != sha(LOCK) or seal["receipt.json"] != sha(
        HERE / "receipt.json"
    ):
        raise ValueError("protocol mismatch")
    if sha(HERE / "cost.json") != seal["cost.json"]:
        raise ValueError("cost receipt changed")
    cards.verify(rows, lock["slots"], receipt, seal)
    main = rows[: compare.N]
    extra = rows[compare.N :]
    real = [r for r in extra if "/" not in r["group"]]
    stress = [r for r in extra if "/" in r["group"]]
    if len(real) != sum(read(HERE / "references.json")["counts"].values()):
        raise ValueError("wrong reference size")
    return compare.summarize(main, real, stress)


def join():
    return {"votes": sha(PUBLIC), "seal": sha(HERE / "seal.json")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reveal", type=Path)
    args = parser.parse_args()
    if args.reveal:
        reveal(args.reveal.resolve())
        write(HERE / "join.json", join())
    if join() != read(HERE / "join.json"):
        raise ValueError("published join changed")
    with PUBLIC.open() as f:
        print(
            json.dumps(
                tally([json.loads(line) for line in f]),
                indent=2,
                sort_keys=True,
                allow_nan=False,
            )
        )
