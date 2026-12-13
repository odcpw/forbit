"""Prespecified, one-use paired test. Exact conditional on discordant hosts."""

from collections import Counter, defaultdict
from math import comb


def decide(policy, rows, prior):
    counts = Counter()
    pairs = defaultdict(Counter)
    seen = set()
    primary = policy["primary"]
    clean = primary + "_UNSEEN"
    for row in rows:
        k = row["kepid"]
        group = row["group"]
        if k in seen or group not in policy["cohorts"]:
            raise ValueError("Duplicate or unexpected host")
        seen.add(k)
        counts[group] += 1
        if "excluded" in row:
            if (
                row["excluded"] not in ("missing quarters", "coverage")
                or "cases" in row
            ):
                raise ValueError("Unexpected exclusion")
            continue
        if set(row["cases"]) != {group, "PLANET", "BLOCK", "BINARY"}:
            raise ValueError("Incomplete case set")
        for name, (a, b) in row["cases"].items():
            if type(a) is not bool or type(b) is not bool:
                raise ValueError("Non-boolean result")
            pairs[name][a, b] += 1
            if name == primary and k not in prior:
                pairs[clean][a, b] += 1
    if counts != policy["cohorts"] or not set(prior) <= seen:
        raise ValueError("Incomplete holdout")
    results = {}
    reasons = []
    for name in [*policy["positive"], *policy["negative"], clean]:
        tally = pairs[name]
        up, down = tally[False, True], tally[True, False]
        n = up + down
        p = sum(comb(n, j) for j in range(up, n + 1)) / 2**n
        results[name] = dict(
            n=sum(tally.values()),
            original=tally[True, True] + down,
            wider=tally[True, True] + up,
            gained=up,
            lost=down,
        )
        if name in (primary, clean):
            results[name]["p"] = p
            if p > policy["alpha"] or up <= down:
                reasons.append(name + " superiority unproven")
        if (
            name in policy["cohorts"]
            and sum(tally.values()) < policy["minimum_class_fraction"] * counts[name]
        ):
            reasons.append(name + " coverage")
        if name in policy["negative"] and up > down:
            reasons.append(name + " more passes")
        if name == "PLANET" and up < down:
            reasons.append("Fewer injected planets recovered")
    return dict(
        pairs=results,
        passed=not reasons,
        reasons=reasons,
        prior=len(prior),
        hosts=results["PLANET"]["n"],
        reserved=len(rows),
    )
