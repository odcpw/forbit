"""Offline recount from saved powers and fit diagnostics, without astronomy packages."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import sys


def check(ok, what):
    if not ok:
        raise ValueError(what)


def decision(arm, m):
    confidence = None
    if "failure" in m:
        side = None
    elif arm == "forbit":
        p = m["powers"]
        side = int(p[1][1] > p[1][0])
        ratios = []
        for pair, floor in zip(p, m["controls"], strict=True):
            win, lose = pair[side], pair[1 - side]
            if win > max(floor, lose) and floor > 0:
                ratios.append((win - lose) / floor)
        if len(ratios) == 3:
            confidence = min(ratios)
    else:
        a, b = m["relative"]
        side = int(b > a)
        prob = m["compatibility"][side]
        if m["significance"] > 5 and max(a, b) > 0.5 and prob > 0:
            confidence = prob * (2 * max(a, b) - 1)
    check((side, confidence) == (m["choice"], m["score"]), arm + " decision")
    return side, confidence or 0


def bound(k, n):
    # Invert the lower binomial tail directly, without a beta quantile.
    low, high = 0.0, 1.0
    for _ in range(50):
        p = (low + high) / 2
        cdf = math.fsum(
            math.comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(k + 1)
        )
        if cdf > 0.05:
            low = p
        else:
            high = p
    return round(high, 6)


def audit(directory, result="results.json"):
    def load(name, expected=None):
        blob = (directory / name).read_bytes()
        check(expected is None or sha256(blob).hexdigest() == expected, name)
        return json.loads(blob)

    plan, report = load("thresholds.json"), load(result)
    check(
        (directory / "predictions.sha256").read_text().strip() == plan["predictions"],
        "seal",
    )
    doc = load("predictions.json", plan["predictions"])
    pred = doc["records"]
    tickets = load("inputs.json", doc["inputs"])
    lock = load("coverage.json", doc["coverage"])
    roster = load("roster.json", lock["roster"])["rows"]
    check(
        [x["field"] for x in lock["rows"]] == [x["field"] for x in roster],
        "field order",
    )
    check(
        {k: r["state"] for k, r in tickets.items()}
        == {k: r["state"] for k, r in pred.items()},
        "input status",
    )
    available = sum(v["state"] == "ok" for v in pred.values())
    check(len(pred) == 1024 and len(roster) == 256, "size")
    print(f"Sealed records: {available} usable of {len(pred)}")
    for arm, rule in plan["cuts"].items():
        calls = 0
        failures = Counter()
        for case in pred.values():
            if case["state"] != "ok":
                continue
            m = case[arm]
            _, score = decision(arm, m)
            calls += int(score > rule["cut"])
            if "failure" in m:
                failures[m["failure"]] += 1
        ref = report["test"][arm]
        check(
            ref["correct"] + ref["wrong"] + ref["held"] == ref["enrolled"] == 192,
            arm + " total",
        )
        check((ref["measured"] + rule["n"]) * 4 == available, arm + " fields")
        check(
            bound(ref["unsafe"], ref["measured"]) == ref["unsafe_upper95_iid"],
            arm + " bound",
        )
        check(
            sum(a["right"] for a in ref["depth"].values()) == ref["correct"],
            arm + " depths",
        )
        check(
            sum(rule["failures"].values()) + sum(ref["failures"].values())
            == sum(failures.values()),
            arm + " failures",
        )
        print(
            arm,
            "all-split calls across all roles",
            calls,
            "fit failures",
            dict(failures),
        )
    paired = report["paired"]
    margins = [abs(d) for d in paired["sector_differences"].values() if d]
    difference = sum(paired["sector_differences"].values())
    net = (
        report["test"]["forbit"]["correct"] - report["test"]["tess_localize"]["correct"]
    )
    check(net == difference == paired["forbit_only"] - paired["reference_only"], "net")
    tail = sum(sum(v) >= net for v in product(*[(x, -x) for x in margins]))
    check(tail / 2 ** len(margins) == paired["one_sided_p"], "sector tail")
    if not all((directory / (part + "-key.json")).exists() for part in ("cal", "test")):
        print(
            "Public checks only. Without both original answer files this cannot verify labels, operating points or recoveries."
        )
        return
    fields = {}
    tokens = []
    for split, size in [("cal", 64), ("test", 192)]:
        key = load(split + "-key.json", load("commitments.json")[split])
        check(
            len(key) == size
            and set(key) == {r["field"] for r in roster if r["split"] == split},
            split,
        )
        for name, k in key.items():
            cases = {role: pred[token] for role, token in k["ids"].items()}
            check(set(cases) == {"target", "empty", "other_rate", "third"}, "roles")
            tokens.extend(k["ids"].values())
            [state] = {v["state"] for v in cases.values()}
            if state == "ok":
                fields[name] = split, k["host"], cases
    check(len(set(tokens)) == len(pred) == 1024 and len(roster) == 256, "coverage")
    hit = {}
    for arm in ("forbit", "tess_localize"):
        scores = {}
        calibration = []
        failures = {s: Counter() for s in ("cal", "test")}
        for name, (split, host, cases) in fields.items():
            for label, item in cases.items():
                if "failure" in item[arm]:
                    failures[split][label + "/" + item[arm]["failure"]] += 1
            calls = {role: decision(arm, v[arm]) for role, v in cases.items()}
            side, value = calls.pop("target")
            negatives = {role: s for role, (_, s) in calls.items()}
            worst = max(value if side != host else 0, *negatives.values())
            if split == "cal":
                calibration.append(worst)
            else:
                scores[name] = side == host, value, negatives, worst
        n = len(calibration)
        cut = sorted(calibration, reverse=True)[(n + 1) // 20 - 1]
        rule = plan["cuts"][arm]
        check(
            n >= 56
            and rule["n"] == n
            and rule["cut"] == cut
            and rule["errors"] == sum(x > cut for x in calibration),
            arm + " cut",
        )
        totals = Counter()
        hit[arm] = set()
        for name, (right, value, negatives, worst) in scores.items():
            if value > cut and right:
                hit[arm].add(name)
            totals["wrong"] += value > cut and not right
            totals["unsafe"] += worst > cut
            totals["any_control"] += max(negatives.values()) > cut
            totals.update(role for role, s in negatives.items() if s > cut)
        ref = report["test"][arm]
        check(
            dict(failures["cal"]) == rule["failures"]
            and dict(failures["test"]) == ref["failures"],
            arm + " failures",
        )
        good = len(scores)
        correct = len(hit[arm])
        check(
            (
                correct,
                totals["wrong"],
                192 - correct - totals["wrong"],
                good,
                totals["unsafe"],
                bound(totals["unsafe"], good),
            )
            == tuple(
                ref[k]
                for k in (
                    "correct",
                    "wrong",
                    "held",
                    "measured",
                    "unsafe",
                    "unsafe_upper95_iid",
                )
            ),
            arm + " confusion",
        )
        check(
            all(totals[k] == v for k, v in ref["controls"].items()), arm + " controls"
        )
        print(
            arm,
            "cut",
            cut,
            "correct",
            correct,
            "wrong",
            totals["wrong"],
            "unsafe",
            totals["unsafe"],
        )
    sectors = Counter()
    for r in roster:
        if r["split"] == "test":
            sectors[str(r["sector"])] += (r["field"] in hit["forbit"]) - (
                r["field"] in hit["tess_localize"]
            )
    check(dict(sectors) == report["paired"]["sector_differences"], "sector totals")
    print("Sector sign-flip tail", tail, "/", 2 ** len(margins))


if __name__ == "__main__":
    audit(Path(sys.argv[1]), *sys.argv[2:])
