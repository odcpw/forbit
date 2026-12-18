"""Offline diagnostic only. Requires the retired seed and previously scored result."""

import argparse
import json
from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import experiment as ex

require = ex.require


def alternatives(task):
    seed, i = task
    name, first, bank, inventory, reveal = ex.population.host(seed, i)
    options = ex.clocks.compare([first], bank)[0]
    plan = ex.assign(first, options, inventory)
    if plan is None:
        return name, plan, None, None
    forecast = ex.rank(first, options, plan, reveal)

    def score(t):
        (period, rank), _ = ex.rivals.decide(first, t, options)
        require(period == plan["period"], "nomination changed")
        return rank

    cap = inventory[0]["bytes"]
    scores = [score(reveal(row["sector"])) for row in inventory if row["bytes"] <= cap]
    return name, plan, forecast, dict(lo=min(scores), hi=max(scores), k=score(None))


def diagnose(workers):
    seed = bytes.fromhex((HERE / "retired-seed.hex").read_text())
    require(ex.digest(seed) == ex.seal("seed"), "wrong trial")
    original = json.loads((HERE / "simulation.json").read_bytes())
    tasks = ((seed, i) for i in range(ex.SIZE * ex.QUEUES))
    rows = list(ex.mapped(alternatives, tasks, workers))
    require(
        ex.digest(ex.encode([(name, p) for name, p, _, _ in rows])) == ex.seal("plans"),
        "changed choices",
    )
    require(
        ex.digest(ex.encode({name: r for name, _, r, _ in rows}))
        == ex.seal("forecast"),
        "changed ranking",
    )
    counts = Counter()
    versus = {a: Counter() for a in ("physics", "combined", "legacy")}
    for start in range(0, len(rows), ex.SIZE):
        queue = []
        for i in range(start, start + ex.SIZE):
            name, p, r, s = rows[i]
            key, label = ex.population.truth(seed, i)
            require(name == key, "order")
            if p is None:
                continue
            ok = ex.challenge.score(label, p["period"])
            queue.append((name, ok, dict(**r["ranks"], **s)))

        def hit(good, bad):
            return (
                bool(queue)
                and min(
                    (-scores[good if ok else bad], key, ok) for key, ok, scores in queue
                )[2]
            )

        can = hit("hi", "lo")
        must = hit("lo", "hi")
        has = any(ok for _, ok, _ in queue)
        counts["no_correct_nomination"] += int(not has)
        counts["correct_nomination_but_never_wins"] += int(has and not can)
        counts["always_correct"] += int(must)
        counts["depends_on_visit"] += int(can and not must)
        counts["possible"] += int(can)
        k = hit("k", "k")
        counts["K_physical_only"] += int(k)
        for arm, transition in versus.items():
            actual = hit(arm, arm)
            require(must <= actual <= can, "inconsistent bounds")
            transition[
                ("neither", "gain", "loss", "both")[2 * int(k) + int(actual)]
            ] += 1
            counts[arm] += int(actual)
    for arm in versus:
        require(counts[arm] == original["arms"][arm]["correct"], "different trial")
    return dict(
        queues=ex.QUEUES,
        correct_slots=counts,
        vs_physical_K=versus,
        oracle_gain_over_earliest=counts["possible"] - counts["physics"],
        diagnostic_only=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    print(json.dumps(diagnose(parser.parse_args().workers), indent=2, sort_keys=True))
