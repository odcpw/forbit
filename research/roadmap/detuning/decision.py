"""One old and one new decision derived from the same immutable forecast."""

from math import log

import allocation
import compare
import increment
import pairs
import recount
from study import settings
from trial import HERE

OLD = increment.TESTS
NEW = (*OLD, "slip")
summarize_prior = compare.summarize
decide_prior = recount.decide


def panel_decision(test, arms, queue, refs):
    if set(refs) != {"kepler"}:
        raise ValueError("unexpected catalogue groups")
    # Only the legacy diagnostic requires both unavailable Gaia keys.
    empty = {"switched": 0, "lost": 0, "gained": 0, "accepted_lost": 0}
    out = decide_prior(test, arms, queue, dict(refs, rv=empty, eclipse=empty))
    out["absent_reference_groups"] = ["rv", "eclipse"]
    return out


def project(t, policy):
    if not compare.calls(t, 1):
        if t.get("rivals"):
            raise ValueError("unexpected tests")
        return t
    r = t["rivals"]
    two = compare.result(t, 1)["n"] == 2
    joint = two or r["coverage"]["hold"] or r["ephemeris"]["hold"]
    expected = set(NEW)
    if two:
        expected.add("ratio")
    if joint:
        expected.add("coupled")
    if set(r) != expected:
        raise ValueError("missing diagnostic")
    for name, key in (("ratio", "resolved"), ("coupled", "supported")):
        if name in r and (
            type(r[name]["covered"]) is not bool
            or type(r[name][key]) is not bool
            or (r[name][key] and not r[name]["covered"])
        ):
            raise ValueError("invalid support")
    tests = {name: r[name] for name in policy}
    if policy == NEW and joint and r["coupled"]["supported"]:
        for name in ("coverage", "ephemeris"):
            tests[name] = dict(tests[name], hold=False)
    return dict(t, rivals=tests)


def accepted(t, policy):
    return compare.calls(t, 1) and not increment.held(project(t, policy), policy)


def benchmark(rows, real, stress, policy):
    main = [
        dict(r, arms={a: project(t, policy) for a, t in r["arms"].items()})
        for r in rows
    ]

    def other(groups):
        return [dict(r, track=project(r["track"], policy)) for r in groups]

    def holds(t, active=policy):
        return increment.held(t, active)

    with (
        settings(
            compare, HERE=HERE, TESTS=policy, holds=holds, coalition=increment.coalition
        ),
        settings(increment, TESTS=policy, PRIOR=OLD),
        settings(recount, decide=panel_decision),
    ):
        report = summarize_prior(main, other(real), other(stress))
        checked = compare.filtered(main)
    # Subsets use the current policy's effective holds. They cannot describe
    # the old decision if a timing or coverage hold was restored.
    for k in ("challenges", "controls"):
        for field in ("previous_after", "newly_cleared"):
            del report[k][field]
    if len(report["decision"]["gates"]) != 26:
        raise ValueError("changed protocol")
    return report, checked


def matched(previous, current, cap):
    pools = [[], []]
    sizes = []
    for j in range(7):
        trials = [allocation.orders(panel, j) for panel in (previous, current)]
        k = min(cap, *(len(cell) for trial in trials for cell in trial))
        sizes.append(k)
        for pool, trial in zip(pools, trials, strict=True):
            pool.extend(allocation.kept(trial, k)[3])
    return {
        "sizes": sizes,
        "previous": allocation.counts(pools[0]),
        "current": allocation.counts(pools[1]),
        "replaced": len(set(pools[0]) - set(pools[1])),
    }


def group(extra):
    items = {a: {} for a in pairs.PAIRS}
    for row in extra:
        name, idx = row["group"].split("/")
        if idx in items[name]:
            raise ValueError("duplicate paired assignment")
        items[name][idx] = row["track"]
    if not all(set(rows) == set(map(str, range(compare.N))) for rows in items.values()):
        raise ValueError("incomplete pairs")
    return items


def label(t):
    j = compare.pick(t, 1)
    return t["match"][str(j)] if j is not None else {}


def paired_extras(items):
    result = {}
    for a, grouped in items.items():
        tracks = list(grouped.values())

        def count(fn, tracks=tracks):
            return sum(bool(fn(t)) for t in tracks)

        summary = {
            "assigned": len(tracks),
            "inputs": count(lambda t: t.get("present", True)),
            "searched": count(lambda t: "pick" in t),
            "expanded": count(lambda t: compare.calls(t, 1)),
            "slip": count(lambda t: t.get("rivals", {}).get("slip", {}).get("hold")),
        }
        for key, policy in (("previous", OLD), ("current", NEW)):
            summary[key] = {
                "calls": count(lambda t, policy=policy: accepted(t, policy)),
                "aligned": count(
                    lambda t, policy=policy: accepted(t, policy) and label(t)["aligned"]
                ),
            }
        if a in ("twins", "shoulder"):
            blind = [t for t in tracks if "ratio" in t.get("rivals", {})]
            summary["two_to_one"] = {
                "tested": len(blind),
                "aligned": sum(label(t)["aligned"] for t in blind),
                "covered": sum(t["rivals"]["ratio"]["covered"] for t in blind),
                "resolved": sum(t["rivals"]["ratio"]["resolved"] for t in blind),
                "resolved_aligned": sum(
                    t["rivals"]["ratio"]["resolved"] and label(t)["aligned"]
                    for t in blind
                ),
            }
            summary["supplied"] = {
                k: count(lambda t, k=k: label(t).get("supplied", {}).get(k))
                for k in ("covered", "resolved")
            }
        result[a] = summary

    wins = losses = restored = lost = cleared = introduced = 0
    for i, null in items["drift"].items():
        positive = items["drift_plus"][i]
        before, after = [accepted(null, k) for k in (OLD, NEW)]
        was, now = [
            accepted(positive, k) and label(positive)["aligned"] for k in (OLD, NEW)
        ]
        saved = before and not after
        harm = (after and not before) or (was and not now)
        cleared += saved
        introduced += after and not before
        restored += now and not was
        lost += was and not now
        wins += saved and not harm
        losses += harm
    result["contrast"] = {
        "wins": wins,
        "losses": losses,
        "cleared": cleared,
        "introduced": introduced,
        "restored": restored,
        "lost": lost,
        "log_e": wins * log(1.5) + losses * log(0.5),
        "net_interval": increment.interval(wins, losses),
    }
    result["complete_drift_pairs"] = sum(
        "pick" in null and "pick" in items["drift_plus"][i]
        for i, null in items["drift"].items()
    )

    def flag(t, supplied):
        if supplied:
            return label(t).get("supplied", {}).get("resolved", False)
        return (
            t.get("rivals", {}).get("ratio", {}).get("resolved", False)
            and label(t)["aligned"]
        )

    result["shape_comparison"] = {}
    for name, supplied in (("supplied", True), ("blind_aligned", False)):
        x = [
            (flag(t, supplied), flag(items["shoulder"][i], supplied))
            for i, t in items["twins"].items()
        ]
        w = x.count((False, True))
        l = x.count((True, False))
        result["shape_comparison"][name] = {
            "shoulder_only": w,
            "twins_only": l,
            "both": x.count((True, True)),
            "neither": x.count((False, False)),
            "net_interval": increment.interval(w, l),
        }
    return result


def transitions(before, after):
    out = {}
    for arm in ("faint", "strong"):
        x = [compare.correct(r, arm, 1) for r in before]
        y = [compare.correct(r, arm, 1) for r in after]
        out[arm] = {
            "gained": sum(b and not a for a, b in zip(x, y, strict=True)),
            "lost": sum(a and not b for a, b in zip(x, y, strict=True)),
        }
    return out


def ambiguity(rows, arm):
    tracks = [
        r["arms"][arm] for r in rows if r["n"] == 2 and compare.correct(r, arm, 1)
    ]
    return {
        "correct": len(tracks),
        "supported": sum(t["rivals"]["coupled"]["supported"] for t in tracks),
        "resolved": sum(t["rivals"]["ratio"]["resolved"] for t in tracks),
    }


def summarize(rows, real, extra):
    stress = [r for r in extra if r["group"].split("/")[0] in pairs.CHALLENGES]
    paired = group(
        [r for r in extra if r["group"].split("/")[0] not in pairs.CHALLENGES]
    )
    prev, before = benchmark(rows, real, stress, OLD)
    now, after = benchmark(rows, real, stress, NEW)
    counts = paired_extras(paired)
    budget = matched(before, after, allocation.CAP)
    change = transitions(before, after)
    guards = {
        "harm": now["paired"]["harm"] <= prev["paired"]["harm"],
        "original_stress": now["challenges"]["after"] <= prev["challenges"]["after"],
        "positive_preservation": not any(v["lost"] for v in change.values()),
        "reviews": budget["current"]["correct"] >= budget["previous"]["correct"]
        and budget["current"]["off_target"] <= budget["previous"]["off_target"],
        "drift_coverage": counts["complete_drift_pairs"] >= 359,
        "drift_evidence": counts["contrast"]["log_e"] >= log(40),
        "drift_preservation": counts["contrast"]["lost"] == 0,
    }
    return {
        "previous": prev,
        "current": now,
        "paired_extras": counts,
        "transitions": change,
        "two_to_one": {arm: ambiguity(rows, arm) for arm in ("faint", "strong")},
        "matched": {
            "primary": budget,
            "stress": matched(before, after, allocation.STRESS),
        },
        "requirements": guards,
        "passes": now["decision"]["passes"] and all(guards.values()),
        "promoted": False,
    }
