"""Single evaluation of sealed paired decisions. No fit uses test outcomes."""

from collections import Counter
import math

from scipy.stats import binom

import calibration
import detect
import population as pop

CHECKS = {
    "physics": ["K", "selective"],
    "refined": ["physics"],
    "expanded": ["physics"],
}
HARM = ("controls", "wrong_period", "false_reviews")
PROTECT = ("faint_correct", "weak_correct")
require = pop.require


def error_type(label, p):
    if pop.base.score(label, p):
        return "correct"
    if label["kind"] != "target":
        return label["kind"]
    ratio = p / label["period"]
    if 0.99 < ratio < 1.01:
        return "near"
    if any(math.isclose(ratio, k, rel_tol=0.002) for k in (0.5, 2)):
        return "harmonic"
    return "other"


def paired(a, b):
    changes = Counter(
        dict.fromkeys(("wins", "losses", "both", "neither", "different_host"), 0)
    )
    for (i, good), (j, old) in zip(a, b, strict=True):
        changes[("neither", "wins", "losses", "both")[int(good) + 2 * int(old)]] += 1
        changes["different_host"] += i != j
    return {**changes, "net": changes["wins"] - changes["losses"]}


def report(records, model, group):
    arms = detect.ARMS
    totals = {
        a: Counter(
            dict.fromkeys(
                ("nominated", "correct_nominees", "correct", "empty", *HARM, *PROTECT),
                0,
            )
        )
        for a in arms
    }
    results = {a: [] for a in arms}
    x, y = [], []
    kinds, extra = Counter(), Counter()
    strong = Counter()
    for start in range(0, len(records), 4):
        queues = {a: [] for a in arms}
        for key, label, row in records[start : start + 4]:
            scores = row["scores"]
            require(set(scores) == set(arms), "missing method")
            kinds[label["kind"]] += 1
            original = scores["physics"]
            new = scores["expanded"]
            require(
                not original or new == original, "changed existing clock in expansion"
            )
            require(0 <= row["extra"] <= 3, "proposal limit")
            extra["added_periods"] += row["extra"]
            extra["hosts_with_added_periods"] += bool(row["extra"])
            if new and not original:
                extra["new_nominees"] += 1
                if pop.base.score(label, new[0]):
                    extra["correct_" + label["mode"]] += 1
                else:
                    extra["incorrect"] += 1
            if original:
                strong[row["reason"]] += 1
            for a, q in scores.items():
                if a not in ("expanded", "both"):
                    require(bool(q) == bool(original), "changed nomination")
                    if q and a != "refined":
                        require(q[0] == original[0], "changed period")
                if a in ("refined", "both"):
                    other = original if a == "refined" else new
                    require(
                        bool(q) == bool(other) and (not q or q[1] == other[1]),
                        "rank changed in timing arm",
                    )
                if q:
                    p, rank = q
                    require(
                        math.isfinite(rank) and math.isfinite(p) and p > 0,
                        "invalid decision",
                    )
                    totals[a]["nominated"] += 1
                    totals[a]["correct_nominees"] += int(pop.base.score(label, p))
                    queues[a].append((-rank, key, p, label))
        for a, queue in queues.items():
            c = totals[a]
            if not queue:
                results[a].append((None, False))
                c["empty"] += 1
                continue
            score, key, p, label = min(queue)
            outcome = error_type(label, p)
            ok = outcome == "correct"
            results[a].append((key, ok))
            c[outcome] += 1
            if ok:
                for sub in ("weak", "faint"):
                    c[sub + "_correct"] += int(label[sub])
            else:
                c["false_reviews"] += 1
                c["wrong_period" if label["kind"] == "target" else "controls"] += 1
            if a == "physics":
                x.append(-score)
                y.append(int(ok))
    n = len(records) // 4
    require(
        all(
            c["correct"] + c["false_reviews"] + c["empty"] == n for c in totals.values()
        ),
        "unbalanced",
    )
    checks = {}
    for arm, controls in CHECKS.items():
        tests = {}
        for control in controls:
            pair = paired(results[arm], results[control])
            if arm == "refined":
                require(pair["different_host"] == 0, "timing changed winner")
            minimum = 32 if arm == "physics" and group == "simulation" else 1
            gates = dict(gain=pair["net"] >= minimum)
            if group == "simulation":
                w, l = pair["wins"], pair["losses"]
                pair["one_sided"] = float(binom.sf(w - 1, w + l, 0.5)) if w + l else 1.0
                gates["paired"] = pair["one_sided"] <= 0.01
            for k in HARM:
                gates[k] = totals[arm][k] <= totals[control][k]
            for k in PROTECT:
                gates[k] = totals[arm][k] >= totals[control][k]
            tests[control] = dict(pair=pair, gates=gates, passed=all(gates.values()))
        checks[arm] = dict(
            contrasts=tests, passed=all(t["passed"] for t in tests.values())
        )
    diagnostic = {
        k: paired(results["physics"], results[k])
        for k in ("K_physics", *detect.DIAGNOSTICS)
    }
    return dict(
        cohort=group,
        queues=n,
        classes=kinds,
        arms={a: totals[a] for a in (*detect.ORIGINAL, "expanded", "both")},
        checks=checks,
        physical_vs_omissions=diagnostic,
        expansion=extra,
        dominant_terms=strong,
        calibration=calibration.evaluate(model, x, y),
        promoted=False,
    )
