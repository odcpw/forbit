"""Only join outcomes after the visit choices and both ranks have been sealed."""

from collections import Counter
import math

from scipy.stats import beta, binom

import challenge
import population
from experiment import ARMS, PRICING, QUEUES, SIZE, validate

require = challenge.require
SAFETY = ("false_reviews", "controls", "wrong_period", "empty")
RECALL = ("faint_correct", "weak_correct")


def interval(x, n):
    """Two-sided 97.5% exact marginal binomial limits."""
    return (
        0.0 if not x else float(beta.ppf(0.0125, x, n - x + 1)),
        1.0 if x == n else float(beta.isf(0.0125, x + 1, n - x)),
    )


def paired(new, old):
    require(len(new) == len(old) == QUEUES, "queue count")
    transitions = Counter()
    changes = 0
    for (a, aid), (b, bid) in zip(new, old, strict=True):
        changes += aid != bid
        transitions[("neither", "wins", "losses", "both")[int(a) + 2 * int(b)]] += 1
    w, l = transitions["wins"], transitions["losses"]
    lw, hw = interval(w, QUEUES)
    ll, hl = interval(l, QUEUES)
    return dict(
        wins=w,
        losses=l,
        both=transitions["both"],
        neither=transitions["neither"],
        changed=changes,
        net=w - l,
        gain_fraction=(w - l) / QUEUES,
        conservative_interval_95=[lw - hl, hw - ll],
        one_sided=float(binom.sf(w - 1, w + l, 0.5)) if w + l else 1.0,
    )


def evaluate(seed, plans, ranks):
    require(len(plans) == len(ranks) == QUEUES * SIZE, "wrong cohort size")
    require(set(challenge.distinct(plans)) == set(ranks), "mismatched host sets")
    counts = {
        a: Counter(dict.fromkeys(("correct", *SAFETY, *RECALL, "bytes"), 0))
        for a in ARMS
    }
    wins = {a: [] for a in ARMS}
    total, classes = Counter(), Counter()
    for group in range(QUEUES):
        queues = {a: [] for a in ARMS}
        for i in range(group * SIZE, (group + 1) * SIZE):
            name, label = population.truth(seed, i)
            key, plan = plans[i]
            require(name == key, "roster order")
            charges = validate(plan, population.manifest(seed, i))
            record = ranks[name]
            require((record is None) == (plan is None), "changed nomination")
            classes[label["kind"]] += 1
            if plan is None:
                continue
            total["nominees"] += 1
            total["changed_vs_first"] += plan["selected"] != plan["first"]
            total["changed_vs_legacy"] += plan["selected"] != plan["legacy"]
            require(
                record["period"] == plan["period"]
                and set(record["ranks"]) == set(ARMS),
                "changed proposal",
            )
            ok = bool(challenge.score(label, record["period"]))
            total["correct_nominations"] += ok
            for arm, rank in record["ranks"].items():
                require(
                    type(rank) in (float, int) and math.isfinite(rank), "invalid score"
                )
                counts[arm]["bytes"] += charges.get(arm, 0)
                queues[arm].append((-rank, name, ok, label))
            for arm, control in (
                ("chosen", "early"),
                ("combined", "physics"),
                ("combined", "legacy"),
            ):
                if plan[PRICING[arm]] == plan[PRICING[control]]:
                    require(
                        record["ranks"][arm] == record["ranks"][control],
                        "shared visit changed score",
                    )
        for arm, queue in queues.items():
            c = counts[arm]
            if not queue:
                c["empty"] += 1
                wins[arm].append((False, None))
                continue
            _, name, ok, label = min(queue)
            wins[arm].append((ok, name))
            if ok:
                c["correct"] += 1
                c["faint_correct"] += int(label["faint"])
                c["weak_correct"] += int(label["weak"])
            else:
                c["false_reviews"] += 1
                kind = label["kind"]
                if kind == "target":
                    c["wrong_period"] += 1
                else:
                    c["controls"] += 1
                    c[kind] += 1
    require(
        all(
            c["correct"] + c["empty"] + c["false_reviews"] == QUEUES
            for c in counts.values()
        ),
        "unbalanced queue",
    )
    result = counts["combined"]
    tests, gates = {}, {}
    for arm in ARMS:
        if arm == "combined":
            continue
        p = paired(wins["combined"], wins[arm])
        tests[arm] = p
        gates[arm + "_paired"] = p["one_sided"] <= 0.025
        gates[arm + "_gain"] = p["net"] >= (32 if arm in ("early", "K") else 1)
        if arm in ("early", "K"):
            for field in SAFETY:
                gates[arm + "_" + field] = result[field] <= counts[arm][field]
            for field in RECALL:
                gates[arm + "_" + field] = result[field] >= counts[arm][field]
    interaction = (result["correct"] - counts["physics"]["correct"]) - (
        counts["chosen"]["correct"] - counts["early"]["correct"]
    )
    return dict(
        synthetic=True,
        queues=QUEUES,
        per_queue=SIZE,
        cohorts=classes,
        selection=total,
        arms=counts,
        combined_vs=tests,
        interaction_slots=interaction,
        gates=gates,
        simulation_pass=all(gates.values()),
        promoted=False,
    )
