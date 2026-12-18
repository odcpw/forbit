"""Paired experiment controller. Choose sectors and bind ranks in separate passes."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import islice
import json
import math
import os
from pathlib import Path
import secrets
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "joint"), str(HERE.parent / "selective")]
import challenge
import clocks
import planner
import population
import rivals
import selective
import visits

QUEUES, SIZE = 1024, 4
ARMS = ("K", "early", "chosen", "physics", "combined", "legacy")
PRICING = dict(
    early="first",
    chosen="selected",
    physics="first",
    combined="selected",
    legacy="legacy",
)
require = challenge.require


def encode(value):
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()


def digest(raw):
    return sha256(raw).hexdigest()


def seal(tag):
    pairs = (line.split() for line in (HERE / "seals.sha256").read_text().splitlines())
    return challenge.distinct([(k, h) for h, k in pairs])[tag]


def write(path, raw, tag):
    require(len(raw) < 16 * 2**20, "report limit")
    if path.exists():
        require(path.read_bytes() == raw, "preserve previous file")
    else:
        with path.open("xb") as dst:
            dst.write(raw)
    print(digest(raw), tag, flush=True)


def bind(path, tag):
    raw = path.read_bytes()
    require(digest(raw) == seal(tag), f"changed {tag}")
    return json.loads(raw, object_pairs_hook=challenge.distinct)


def validate(plan, inventory):
    require(len(inventory) > 0, "missing inventory")
    prices = challenge.distinct([(e["sector"], e["bytes"]) for e in inventory])
    require(all(type(v) is int and v > 0 for v in prices.values()), "bad cost")
    if plan is None:
        return {}
    first = min(inventory, key=lambda v: (v["start"], v["sector"]))
    require(plan["first"] == first["sector"] and 0 <= plan["bits"] <= 1, "bad forecast")
    require(math.isfinite(plan["period"]) and plan["period"] > 0, "bad period")
    charges = {k: prices[plan[arm]] for k, arm in PRICING.items()}
    require(max(charges.values()) <= first["bytes"], "exceeded first-sector cost")
    return charges


def assign(first, options, inventory):
    previous = visits.from_options(first, options, inventory)
    if previous is None:
        require(not options or options[0]["alternatives"], "ambiguous nomination")
        return None
    pick = planner.choose(first, options, inventory)
    plan = dict(
        first=previous["first"],
        legacy=previous["selected"],
        selected=int(pick["sector"]),
        bits=round(float(pick["bits"]), 9),
        period=previous["lead"]["period"],
    )
    validate(plan, inventory)
    return plan


def rank(first, options, plan, read):
    if plan is None:
        require(not options or options[0]["alternatives"], "lost nominee")
        return None
    winner = options[0]
    period = winner["period"]
    require(not winner["alternatives"] and period == plan["period"], "changed clock")
    primary = clocks.prepare(first)
    original = selective.rank(winner["fit"])
    results = {"K": round(original, 8)}
    why = {}
    for sector in sorted(set(plan[k] for k in PRICING.values())):
        later = read(sector)
        require(later[0] == "T" and np.all(later[4] == sector), "unrequested sector")
        require(len(later[1]) and later[1][0] > first[1][-1], "unordered visits")
        change, reason = selective.later(primary, clocks.prepare(later), winner)
        (proposed, score), explanation = rivals.decide(first, later, options)
        require(
            proposed == period and math.isfinite(score + change),
            "changed primary decision",
        )
        for arm, key in PRICING.items():
            if plan[key] != sector:
                continue
            old = arm in ("early", "chosen")
            results[arm] = round(float(original + change if old else score), 8)
            why[arm] = reason if old else explanation
    require(set(results) == set(ARMS), "missing arm")
    return dict(period=period, ranks=results, explanations=why)


def system(task):
    seed, index, assignments = task
    name, first, bank, inventory, reveal = population.host(seed, index)
    options = clocks.compare([first], bank)[0]
    if assignments is None:
        return name, assign(first, options, inventory)
    key, plan = assignments
    require(key == name, "changed order")
    validate(plan, inventory)
    return name, rank(first, options, plan, reveal)


def mapped(function, source, workers):
    if workers == 1:
        yield from map(function, source)
        return
    with ProcessPoolExecutor(workers) as pool:
        it = iter(source)
        while batch := list(islice(it, workers * 12)):
            yield from pool.map(function, batch, chunksize=2)


def simulate(seed, workers, plans=None):
    n = QUEUES * SIZE
    require(len(seed) == 32, "seed length")
    if plans is not None:
        require(len(plans) == n, "roster size")
    tasks = ((seed, i, None if plans is None else plans[i]) for i in range(n))
    rows = list(mapped(system, tasks, workers))
    indexed = challenge.distinct(rows)
    return rows if plans is None else indexed


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["prepare", "plan", "predict", "score", "recount"]
    )
    parser.add_argument("folder", nargs="?", type=Path)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = parser.parse_args()
    root = args.folder
    if root is None and args.action != "recount":
        parser.error("supply the private run directory")
    if args.action == "prepare":
        root.mkdir(mode=0o700, exist_ok=False)
        write(root / "seed", secrets.token_bytes(32), "seed")
        return
    if args.action == "recount":
        seed = bytes.fromhex((HERE / "retired-seed.hex").read_text())
    else:
        seed = (root / "seed").read_bytes()
    require(digest(seed) == seal("seed"), "wrong seed")
    if args.action == "plan":
        write(root / "plans.json", encode(simulate(seed, args.workers)), "plans")
        return
    if args.action == "recount":
        plans = simulate(seed, args.workers)
        require(digest(encode(plans)) == seal("plans"), "visit choices changed")
    else:
        plans = bind(root / "plans.json", "plans")
    if args.action == "predict":
        write(
            root / "forecast.json",
            encode(simulate(seed, args.workers, plans)),
            "forecast",
        )
        return
    if args.action == "recount":
        ranks = simulate(seed, args.workers, plans)
        require(digest(encode(ranks)) == seal("forecast"), "predictions changed")
    else:
        ranks = bind(root / "forecast.json", "forecast")
    import scoring

    result = scoring.evaluate(seed, plans, ranks)
    if args.action == "recount":
        require(
            result == json.loads((HERE / "simulation.json").read_bytes()),
            "score mismatch",
        )
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
