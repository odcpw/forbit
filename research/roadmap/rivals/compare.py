"""Paired comparisons, equal occupied reviews and attribution across overlapping tests."""

import sys
from collections import Counter
from itertools import combinations, permutations
from math import factorial, log
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "lattice"), str(HERE.parent / "competing")]
import allocation
import recount
from bind import read
from challenges import CHALLENGES
from evaluate import ARMS, BANDS, N, accepted, calls, correct, paired, pick, result
from scipy.stats import binom
from score_rivals import TESTS


def holds(t, active=TESTS):
    return any(t.get("rivals", {}).get(name, {}).get("hold", False) for name in active)


def test_card(t):
    info = t.get("rivals", {})
    if set(info) != (set(TESTS) if calls(t, 1) else set()):
        raise ValueError("missing test or wrong eligibility")
    if any(type(v["hold"]) is not bool for v in info.values()):
        raise ValueError("invalid hold")


def as_policy(t):
    """Project trial indices to policy 0 and 1, even if both selected one clock."""
    if "pick" not in t:
        return t
    v = {
        "tie": t["tie"],
        "pick": [0, 1],
        "checks": {str(m): result(t, m).copy() for m in (0, 1)},
    }
    if holds(t):
        # Only the expanded policy may withhold a call. Neither clock,
        # acceptance nor the original joint-fit diagnostics are altered.
        v["checks"]["1"].pop("margin")
    if "clock" in t:
        v["clock"] = [m for m in (0, 1) if pick(t, m) in t["clock"]]
    return v


def filtered(rows):
    return [dict(r, arms={a: as_policy(t) for a, t in r["arms"].items()}) for r in rows]


def coalition(bundles):
    """A host clears only when every offending call on it has been held."""
    live = [[t for t in group if calls(t, 1)] for group in bundles]
    live = [ts for ts in live if ts]

    def removed(active):
        return sum(all(holds(t, active) for t in ts) for ts in live)

    table = {
        "+".join(c): removed(c)
        for size in range(1, len(TESTS) + 1)
        for c in combinations(TESTS, size)
    }
    credit = Counter()
    for order in permutations(TESTS):
        previous = 0
        for j, name in enumerate(order):
            now = removed(order[: j + 1])
            credit[name] += now - previous
            previous = now
    cleared = removed(TESTS)
    if sum(credit.values()) != factorial(len(TESTS)) * cleared:
        raise ValueError("double counted hosts")
    return {
        "before": len(live),
        "cleared": cleared,
        "after": len(live) - cleared,
        "subsets": table,
        "credit": {k: v / factorial(len(TESTS)) for k, v in credit.items()},
    }


def counts(tracks):
    live = [t for t in tracks if calls(t, 1)]
    return {
        "slots": len(tracks),
        "inputs": sum(t.get("present", True) for t in tracks),
        "searched": sum("pick" in t for t in tracks),
        "cone": sum(calls(t, 0) for t in tracks),
        "expanded": len(live),
        "survived": sum(not holds(t) for t in live),
        "held_by": {n: sum(holds(t, [n]) for t in live) for n in TESTS},
        "combinations": dict(
            Counter("+".join(n for n in TESTS if holds(t, [n])) or "none" for t in live)
        ),
    }


def alternatives(extra):
    groups = [{} for _ in range(N)]
    for r in extra:
        name, i = r["group"].split("/")
        if name not in CHALLENGES or not 0 <= int(i) < N or name in groups[int(i)]:
            raise ValueError("alternative membership")
        groups[int(i)][name] = r["track"]
    if not all(set(g) == set(CHALLENGES) for g in groups):
        raise ValueError("missing challenge")
    res = coalition([list(g.values()) for g in groups])
    res["complete"] = sum(all("pick" in t for t in g.values()) for g in groups)
    res["tracks"] = {a: counts([g[a] for g in groups]) for a in CHALLENGES}
    res["log_e"] = res["cleared"] * log(1.5) + res["after"] * log(0.5)
    return res


def references(rows):
    groups = {}
    for label, n in read(HERE / "references.json")["counts"].items():
        tracks = [r["track"] for r in rows if r["group"] == label]
        if len(tracks) != n:
            raise ValueError("wrong reference count")

        def hit(t, m):
            return recount.match(t, m).get("exact", False)

        item = {
            "calls": counts(tracks),
            "switched": sum(pick(t, 0) != pick(t, 1) for t in tracks),
            "lost": sum(hit(t, 0) and not hit(t, 1) for t in tracks),
            "gained": sum(hit(t, 1) and not hit(t, 0) for t in tracks),
            "accepted_lost": sum(
                hit(t, 0) and accepted(t, 0) and not (hit(t, 1) and accepted(t, 1))
                for t in tracks
            ),
        }
        for m, name in enumerate(recount.POLICIES):
            item[name] = {
                **{
                    k: sum(recount.match(t, m).get(k, False) for t in tracks)
                    for k in ("multiple", "exact", "half", "double", "kepler_exact")
                },
                "accepted_exact": sum(hit(t, m) and accepted(t, m) for t in tracks),
                "supported_exact": sum(
                    hit(t, m) and result(t, m).get("short", False) for t in tracks
                ),
            }
        groups[label] = item
    return groups


def review(raw, guarded, cap):
    # The unfiltered expanded pool is a superset. Score its two rankings
    # at exactly the same k as the cone/guarded comparison in each round.
    out = allocation.budget(guarded, cap, N)
    extra = [[], []]
    shortfall = 0
    for old, round_data in zip(raw, out["rounds"], strict=True):
        k = round_data["occupied"]
        shortfall += min(cap, len(old[0]), len(old[2])) - k
        prior = allocation.kept(old, k)
        if any(len(group) != k for group in prior):
            raise ValueError("changed occupancy")
        round_data["raw_eligible"] = len(old[2])
        round_data["raw_counts"] = [allocation.counts(x) for x in prior[2:]]
        for dest, items in zip(extra, prior[2:], strict=True):
            dest.extend(items)
    out["lost_slots"] = shortfall
    out["unguarded"] = {
        name: allocation.counts(x)
        for name, x in zip(("margin", "value"), extra, strict=True)
    }
    return out


def summarize(rows, real, stress):
    if len(rows) != N:
        raise ValueError("wrong cohort")
    for r in rows:
        for t in r["arms"].values():
            test_card(t)
    for r in real + stress:
        test_card(r["track"])
    checked = filtered(rows)
    refs = references(real)
    challenge = alternatives(stress)
    controls = coalition([[r["arms"][a] for a in ("pure", "variable")] for r in rows])
    test = paired(checked)
    if controls["after"] != test["harm"]:
        raise ValueError("control mismatch")
    arms = {}
    lost = []
    for a in ARMS:
        tracks = [r["arms"][a] for r in rows]
        data = counts(tracks)
        if a in ("strong", "faint", "long"):
            data["cone_correct"] = sum(correct(r, a, 0) for r in rows)
            data["expanded_correct"] = sum(correct(r, a, 1) for r in rows)
            data["retained_correct"] = sum(correct(r, a, 1) for r in checked)
        if a in ("faint", "strong"):
            gains = Counter()
            for r in rows:
                t = r["arms"][a]
                if not correct(r, a, 1):
                    continue
                if holds(t):
                    lost.append(t)
                elif not correct(r, a, 0):
                    k = (
                        "missing_period"
                        if not any(i < 6 for i in t["period"])
                        else (
                            "missing_phase"
                            if not any(i < 6 for i in t["clock"])
                            else "available"
                        )
                    )
                    gains[k] += 1
            data["gains"] = dict(gains)
        arms[a] = data
    damage = sum(
        any(correct(r, a, 1) and holds(r["arms"][a]) for a in ("faint", "strong"))
        for r in rows
    )
    strata = {}
    for low, high in BANDS:
        for regime in (0, 1):
            part = [
                r for r in checked if low <= r["n"] <= high and r["timing"] == regime
            ]
            if len(part) != 48:
                raise ValueError("strata")
            strata[f"{low}-{high}-timing{regime}"] = paired(part)
    raw = [allocation.orders(rows, i) for i in range(7)]
    guarded = [allocation.orders(checked, i) for i in range(7)]
    main = review(raw, guarded, allocation.CAP)
    decision = recount.decide(test, arms, main, refs)
    before = main["unguarded"]["value"]
    after = main["cells"]["expanded_value"]
    decision["gates"].update(
        paired_damage=damage <= 4,
        coverage=challenge["complete"] >= 359,
        alternative_evidence=challenge["log_e"] >= log(40),
        no_lost_slots=main["lost_slots"] == 0,
        guard_total=after["correct"] >= before["correct"],
        guard_wrong=after["off_target"] <= before["off_target"],
        guard_faint=10 * after["faint"] >= 9 * before["faint"],
    )
    decision["passes"] = all(decision["gates"].values())
    return {
        "decision": decision,
        "paired": test,
        "strata": strata,
        "arms": arms,
        "controls": controls,
        "challenges": challenge,
        "damage": {
            "hosts": damage,
            "tracks": len(lost),
            "held_by": {k: sum(holds(t, [k]) for t in lost) for k in TESTS},
            "boundary_tail": float(binom.cdf(damage, N, 0.03)),
        },
        "references": refs,
        "budget": main,
        "stress": review(raw, guarded, allocation.STRESS),
    }
