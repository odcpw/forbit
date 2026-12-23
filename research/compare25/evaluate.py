"""Freeze calibration thresholds first. Never choose operating points on test cases."""

import math
from pathlib import Path
import sys
from collections import Counter

from scipy.stats import beta

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from batch import roster
from capture import sha, encode, read, require
from plant import ROLES, DEPTHS
from predict import ARMS


def data(split):
    key = read(HERE / f"{split}-key.json")
    require(sha(encode(key)) == read(HERE / "commitments.json")[split], "wrong labels")
    pred = read(HERE / "predictions.json")
    require(
        sha(encode(pred)) == (HERE / "predictions.sha256").read_text().strip(),
        "unsealed scores",
    )
    require(pred["coverage"] == sha((HERE / "coverage.json").read_bytes()), "coverage")
    records = pred["records"]
    rows = [r for r in roster() if r["split"] == split]
    require(
        set(key) == {r["field"] for r in rows} and len(records) == 1024, "enrollment"
    )
    ids = [token for k in key.values() for token in k["ids"].values()]
    require(
        len(set(ids)) == 4 * len(rows) and set(ids) <= records.keys(),
        "incorrect tickets",
    )
    samples = []
    for r in rows:
        k = key[r["field"]]
        rec = {name: records[k["ids"][name]] for name in ROLES}
        [state] = {v["state"] for v in rec.values()}
        samples.append((r, k, rec if state == "ok" else None))
    return samples


def calls(k, rec, arm, cut=0):
    for name, obs in rec.items():
        m = obs[arm]
        score = m["score"]
        if score is not None:
            require(math.isfinite(score) and m["choice"] in (0, 1), "bad prediction")
        if score is not None and score > cut:
            yield (
                ("right" if m["choice"] == k["host"] else "wrong")
                if name == "target"
                else name,
                score,
            )


def calibrate():
    cal = data("cal")
    plan = dict(predictions=(HERE / "predictions.sha256").read_text().strip(), cuts={})
    for arm in ARMS:
        failures = Counter()
        maxima = []
        for r, k, rec in cal:
            if rec is None:
                continue
            for name, v in rec.items():
                if "failure" in v[arm]:
                    failures[name + "/" + v[arm]["failure"]] += 1
            maxima.append(
                max([v for what, v in calls(k, rec, arm) if what != "right"], default=0)
            )
        n = len(maxima)
        rank = math.ceil(95 * (n + 1) / 100)
        require(n >= 56, "insufficient calibration coverage")
        cut = sorted(maxima)[rank - 1]
        plan["cuts"][arm] = dict(
            n=n,
            rank=rank,
            cut=cut,
            failures=dict(failures),
            errors=sum(x > cut for x in maxima),
        )
    return plan


def upper(errors, n):
    return (
        round(float(beta.ppf(0.95, errors + 1, n - errors)), 6) if errors < n else 1.0
    )


def evaluate():
    policy = calibrate()
    require(policy == read(HERE / "thresholds.json"), "unfrozen threshold")
    rows = data("test")
    n = len(rows)
    require(n == 192, "test cases")
    good = sum(rec is not None for _, _, rec in rows)
    require(good > 0, "no data")
    tests = {}
    wins = {arm: set() for arm in ARMS}
    for arm in ARMS:
        cut = policy["cuts"][arm]["cut"]
        totals = Counter()
        failures = Counter()
        positive = Counter()
        depth = {d: Counter() for d in DEPTHS}
        for r, k, rec in rows:
            d = depth[k["ppm"]]
            d["n"] += 1
            if rec is None:
                continue
            for name, v in rec.items():
                if "failure" in v[arm]:
                    failures[name + "/" + v[arm]["failure"]] += 1
            if any("failure" in v[arm] for v in rec.values()):
                totals["failed_fields"] += 1
            choice = rec["target"][arm]["choice"]
            if choice is not None:
                positive[
                    "forced_correct" if choice == k["host"] else "forced_wrong"
                ] += 1
            decisions = {what for what, _ in calls(k, rec, arm, cut)}
            if "right" in decisions:
                wins[arm].add(r["field"])
                d["right"] += 1
            if decisions - {"right"}:
                totals["unsafe"] += 1
            if decisions & set(ROLES[1:]):
                totals["any_control"] += 1
            totals.update(decisions)
        tests[arm] = dict(
            enrolled=n,
            measured=good,
            correct=totals["right"],
            wrong=totals["wrong"],
            held=n - totals["right"] - totals["wrong"],
            sensitivity=totals["right"] / n,
            unsafe=totals["unsafe"],
            unsafe_upper95_iid=upper(totals["unsafe"], good),
            controls={name: totals[name] for name in (*ROLES[1:], "any_control")},
            failed_fields=totals["failed_fields"],
            failures=dict(failures),
            before_gates=dict(positive),
            depth={str(d): dict(n=a["n"], right=a["right"]) for d, a in depth.items()},
        )
    a, b = (wins[name] for name in ARMS)
    sector = Counter()
    for r, _, _ in rows:
        sector[r["sector"]] += int(r["field"] in a) - int(r["field"] in b)
    # Exact sign-flip distribution of whole-sector differences under symmetry.
    law = Counter({0: 1})
    for value in sector.values():
        new = Counter()
        for x, count in law.items():
            new[x + value] += count
            new[x - value] += count
        law = new
    diff = len(a) - len(b)
    p = sum(count for x, count in law.items() if x >= diff) / sum(law.values())
    paired = dict(
        both=len(a & b),
        neither=n - len(a | b),
        forbit_only=len(a - b),
        reference_only=len(b - a),
        difference=diff / n,
        sector_differences={str(k): v for k, v in sector.items()},
        one_sided_p=p,
    )
    qualify = (
        good >= 180
        and not any(a["failures"] for a in policy["cuts"].values())
        and all(
            t["failed_fields"] == 0 and t["unsafe_upper95_iid"] <= 0.05
            for t in tests.values()
        )
    )
    return dict(
        test=tests,
        paired=paired,
        eligible_for_comparison=qualify,
        advance_to_real_sources=bool(qualify and diff / n >= 0.05 and p <= 0.05),
        promote=False,
    )


if __name__ == "__main__":
    action = {"calibrate": calibrate, "test": evaluate}[sys.argv[1]]
    sys.stdout.buffer.write(encode(action()))
