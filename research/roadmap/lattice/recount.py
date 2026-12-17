"""Join once after the public seal. Recount using only anonymous decisions thereafter."""

import argparse
import json
import math
import sys
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "competing")]
import cards
import custody
import evaluate as prior
import physical
from allocation import CAP, STRESS, budget, orders
from custody import LOCK, check, read, roster, sha
from evaluate import ARMS, BANDS, N, accepted, calls, correct, paired, pick
from evidence import verdict

PUBLIC = HERE / "votes.jsonl"
POLICIES = ("cone", "expanded")


def annotate(pred, rank, present, answer, arm):
    t = cards.card(pred, rank, present)
    if pred is None or arm == "untouched":
        return t
    fits = pred["refits"]
    if arm == "reference":
        t["match"] = {}
        for key, value in t["checks"].items():
            match = physical.match(answer, fits[int(key)]["period"], value.get("n"))
            del match["tol"]
            t["match"][key] = match
        return t
    p, e = answer["p"], answer["h"]
    t["peak"] = any(abs(x / p - 1) <= 0.0002 for x in pred["peaks"])
    periods = [b["period"] for b in fits]
    t["period"] = [i for i, x in enumerate(periods) if abs(x / p - 1) <= 0.0002]
    low, high = pred["span"]
    ends = [math.ceil((low - e) / p), math.floor((high - e) / p)]
    t["clock"] = [
        i
        for i in t["period"]
        if all(
            abs(math.remainder(e + j * p - fits[i]["epoch"], periods[i]))
            <= answer["width"] / 2
            for j in ends
        )
    ]
    if arm != "long":
        step = p / answer["n"]
        t["multiple"] = [
            i
            for i, x in enumerate(periods)
            if i not in t["period"]
            and abs(x / (max(1, round(x / step)) * step) - 1) <= 0.0002
        ]
    return t


def reveal(work):
    with redirect_stdout(sys.stderr):
        if check() != custody.intake(work):
            raise ValueError("acquisition changed")
    receipt = read(HERE / "receipt.json")
    if custody.receipt(work) != receipt or sha(work / "packet/receipt.json") != sha(
        HERE / "receipt.json"
    ):
        raise ValueError("task manifest changed")
    predictions = read(work / "forecasts.json")
    tasks = read(work / "packet/tasks.json")
    if predictions.keys() != tasks.keys():
        raise ValueError("prediction membership")
    seal = {k: sha(work / k) for k in ("forecasts.json", "cost.json")}
    seal.update(
        {
            "receipt.json": sha(HERE / "receipt.json"),
            "cards": cards.forecast_digest(predictions, tasks),
        }
    )
    if seal != read(HERE / "seal.json"):
        raise ValueError("forecast seal failed")
    ranks = {k: i for i, k in enumerate(sorted(tasks))}

    def one(k, a, arm):
        return annotate(predictions.pop(k), ranks[k], tasks[k] is not None, a, arm)

    selected = roster("verify", work)
    seed = (work / "seed").read_bytes()
    key = custody.enroll.key
    order = sorted(selected, key=lambda k: key(seed, "queue/" + k))
    rows = []
    for i, (k, a) in enumerate(zip(selected, read(work / "answers.json"), strict=True)):
        if a["tokens"] != {arm: key(seed, f"token/{arm}/{k}") for arm in ARMS} or a[
            "rotation"
        ] != order.index(k) % len(ARMS):
            raise ValueError("assignment changed")
        lo, hi = BANDS[i % 4]
        if not lo <= a["n"] <= hi or a["timing"] != (i // 4) % 2:
            raise ValueError("wrong stratum")
        rows.append(
            {
                "n": a["n"],
                "timing": a["timing"],
                "rotation": a["rotation"],
                "arms": {arm: one(a["tokens"][arm], a, arm) for arm in ARMS},
            }
        )
    for token, a in sorted(read(work / "real/key.json").items()):
        rows.append({"group": a["group"], "track": one(token, a, "reference")})
    if predictions:
        raise ValueError("unscored track")
    tally(rows)
    with PUBLIC.open("x") as f:
        for row in rows:
            print(
                json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False),
                file=f,
            )


def match(t, m):
    return t.get("match", {}).get(str(pick(t, m)), {})


def real_groups(extra):
    out = {}
    for group, count in read(HERE / "references.json")["counts"].items():
        tracks = [r["track"] for r in extra if r["group"] == group]
        if len(tracks) != count:
            raise ValueError("reference membership")

        def hit(t, m):
            return match(t, m).get("exact", False)

        switched = [t for t in tracks if pick(t, 0) != pick(t, 1)]
        pairs = Counter((hit(t, 0), hit(t, 1)) for t in switched)
        out[group] = {
            "enrolled": count,
            "inputs": sum(t.get("present", True) for t in tracks),
            "searched": sum("pick" in t for t in tracks),
            "scanned": sum(bool(t.get("scan", {}).get("masks")) for t in tracks),
            "switched": len(switched),
            "gained": pairs[False, True],
            "lost": pairs[True, False],
            "both": pairs[True, True],
            "neither": pairs[False, False],
            "accepted_lost": sum(
                hit(t, 0) and accepted(t, 0) and not (hit(t, 1) and accepted(t, 1))
                for t in tracks
            ),
        }
        for m, name in enumerate(POLICIES):
            out[group][name] = {
                **{
                    k: sum(match(t, m).get(k, False) for t in tracks)
                    for k in ("multiple", "exact", "half", "double", "kepler_exact")
                },
                "accepted_exact": sum(hit(t, m) and accepted(t, m) for t in tracks),
                "supported_exact": sum(
                    hit(t, m) and prior.result(t, m).get("short", False) for t in tracks
                ),
                "supported_accepted_exact": sum(
                    hit(t, m)
                    and accepted(t, m)
                    and prior.result(t, m).get("short", False)
                    for t in tracks
                ),
                "extra": sum(calls(t, m) for t in tracks),
            }
    return out


def arm_summary(rows, arm):
    # Reuse the locked definitions for stage counts. Distinguish the original
    # opportunity set from opportunities introduced by the seventh clock.
    prepared = []
    for r in rows:
        t = dict(r["arms"][arm])
        if "pick" in t:
            t["eligible"] = [i for i, x in enumerate(t["scores"]) if x is not None]
        prepared.append({"n": r["n"], "arms": {arm: t}})
    info = prior.summary(prepared, arm)
    info["expanded"] = info.pop("cone")
    info["cone"] = info.pop("peak")
    tracks = [r["arms"][arm] for r in rows if "pick" in r["arms"][arm]]
    info["scan"] = dict(Counter(t["scan"]["reason"] for t in tracks))
    info["masks"] = sum(t["scan"]["masks"] for t in tracks)
    info["seventh"] = sum(pick(t, 1) == 6 for t in tracks)
    if arm != "untouched":
        for k in ("period", "clock"):
            info["any_six_" + k] = sum(any(i < 6 for i in t[k]) for t in tracks)
            info["any_including_new_" + k] = info.pop("any_refined_" + k)
    if arm in ("faint", "strong"):
        gains = Counter()
        losses = 0
        for r in rows:
            a, b = [correct(r, arm, m) for m in range(2)]
            losses += int(a and not b)
            if b and not a:
                t = r["arms"][arm]
                key = (
                    "missing_period"
                    if not any(i < 6 for i in t["period"])
                    else (
                        "missing_phase"
                        if not any(i < 6 for i in t["clock"])
                        else "available"
                    )
                )
                gains[key] += 1
        info.update(gains=dict(gains), losses=losses)
    return info


def decide(test, arms, q, refs):
    cells = q["cells"]
    old, margin, new = [
        cells[k] for k in ("cone_margin", "expanded_margin", "expanded_value")
    ]

    # Same numeric margins as the previous study. Keys for its comparator
    # and challenger are positional here. Additional checks are conjunctive.
    def totals(cell):
        return dict(cell, correct_faint=cell["faint"], correct_strong=cell["strong"])

    out = verdict(test, {"peak": totals(old), "cone": totals(new)}, refs)
    gains = arms["faint"]["gains"]
    gates = out["gates"]
    gates.update(
        outside_six=gains.get("missing_period", 0) + gains.get("missing_phase", 0)
        >= 20,
        review_strong=10 * new["strong"] >= 9 * old["strong"],
        priority_faint=new["faint"] > margin["faint"],
        priority_total=new["correct"] >= margin["correct"],
        priority_wrong=new["off_target"] <= margin["off_target"],
        accepted_references=not any(g["accepted_lost"] for g in refs.values()),
    )
    out["passes"] = all(gates.values())
    independent = [refs[g] for g in ("eclipse", "rv")]
    out["gaia_switches"] = sum(g["switched"] for g in independent)
    out["gaia_exact_discordances"] = sum(g["gained"] + g["lost"] for g in independent)
    out["gaia_has_directional_comparison"] = out["gaia_exact_discordances"] > 0
    return out


def tally(all_rows):
    lock = check()
    receipt, seal = read(HERE / "receipt.json"), read(HERE / "seal.json")
    if receipt["lock"] != sha(LOCK) or seal["receipt.json"] != sha(
        HERE / "receipt.json"
    ):
        raise ValueError("broken protocol link")
    cards.verify(all_rows, lock["slots"], receipt, seal)
    rows, extra = all_rows[:N], all_rows[N:]
    if len(rows) != N or len(extra) != sum(
        read(HERE / "references.json")["counts"].values()
    ):
        raise ValueError("wrong size")
    strata = {}
    for lo, hi in BANDS:
        for timing in range(2):
            part = [r for r in rows if lo <= r["n"] <= hi and r["timing"] == timing]
            if len(part) != 48:
                raise ValueError("unbalanced strata")
            strata[f"{lo}-{hi}-timing{timing}"] = paired(part)
    test = paired(rows)
    refs = real_groups(extra)
    arms = {a: arm_summary(rows, a) for a in ARMS}
    rounds = [orders(rows, j) for j in range(len(ARMS))]
    main = budget(rounds, CAP, N)
    return {
        "paired": test,
        "strata": strata,
        "references": refs,
        "arms": arms,
        "budget": main,
        "stress": budget(rounds, STRESS, N),
        "decision": decide(test, arms, main, refs),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reveal", type=Path)
    args = parser.parse_args()
    if args.reveal:
        reveal(args.reveal.resolve())
        custody.write(
            HERE / "join.json", {"votes": sha(PUBLIC), "seal": sha(HERE / "seal.json")}
        )
    if read(HERE / "join.json") != {
        "votes": sha(PUBLIC),
        "seal": sha(HERE / "seal.json"),
    }:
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
