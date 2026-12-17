"""One sealed operator join, then public anonymous replay of every decision."""

import argparse
import json
import math
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "joint17")]
from evidence import CAP, STRESS, N, verdict
from freeze import LOCK, check, read, sha
from inject import ARMS, BANDS
from roster import enroll, roster

POLICIES = ("peak", "cone")
PUBLIC = HERE / "votes.jsonl"


def outcome(o):
    f = o["fit"]
    record = {"flags": o["flags"]}
    if f is not None:
        record.update(n=f["n"], short=f["short"], extra=f["extra"])
        if f["extra"] and not o["flags"]:
            record["margin"] = f["score"] - max(3.5, f["timing_limit"])
    return record


def annotate(pred, token_rank, present, answer, arm):
    """Preserve the six-way opportunity set without releasing periods or epochs."""
    if pred is None:
        return {"present": present, "tie": token_rank}
    from reference import matches

    fit = pred["refits"]
    periods = [v["period"] for v in fit]
    if len(fit) != 6 or pred["winners"][0] != max(
        range(6), key=lambda i: fit[i]["snr"]
    ):
        raise ValueError("bad baseline")
    track = {
        "tie": token_rank,
        "trials": pred["trials"],
        "pick": pred["winners"],
        "eligible": [j for j, s in enumerate(pred["scores"]) if s is not None],
        "checks": {i: outcome(o) for i, o in pred["outcomes"].items()},
    }
    if arm == "reference":
        track["period"] = [i for i, ok in enumerate(matches(answer, periods)) if ok]
        return track
    if arm == "untouched":
        return track
    p, e = answer["p"], answer["h"]
    track["peak"] = any(abs(x / p - 1) <= 0.0002 for x in pred["peaks"])
    track["period"] = [i for i, x in enumerate(periods) if abs(x / p - 1) <= 0.0002]
    low, high = pred["span"]
    ends = [math.ceil((low - e) / p), math.floor((high - e) / p)]
    track["clock"] = [
        i
        for i in track["period"]
        if all(
            abs(math.remainder(e + j * p - fit[i]["epoch"], periods[i]))
            <= answer["width"] / 2
            for j in ends
        )
    ]
    if arm != "long":
        step = p / answer["n"]
        track["multiple"] = [
            i
            for i, x in enumerate(periods)
            if i not in track["period"]
            and abs(x / (max(1, round(x / step)) * step) - 1) <= 0.0002
        ]
    return track


def reveal(work):
    import reference

    lock = check()
    packet = work / "packet"
    physical = work / "physical"
    files = {
        "forecasts.json": work / "forecasts.json",
        "receipt.json": packet / "receipt.json",
        "cost.json": work / "cost.json",
    }
    if read(HERE / "seal.json") != {name: sha(p) for name, p in files.items()}:
        raise ValueError("broken forecast seal")
    if (
        sha(physical / "receipt.json") != lock["references"]
        or sha(work / "acquisition.json") != lock["acquisition"]
    ):
        raise ValueError("intake changed")
    if read(packet / "receipt.json") != {
        "tasks": sha(packet / "tasks.json"),
        "lock": sha(LOCK),
        "answers": sha(work / "answers.json"),
        "reference_key": sha(physical / "key.json"),
    }:
        raise ValueError("broken input seal")
    reference.check(physical)
    if reference.receipt(physical) != read(physical / "receipt.json") or read(
        physical / "commitment.json"
    ) != read(HERE / "references.json"):
        raise ValueError("reference key or photometry changed")
    tasks = read(packet / "tasks.json")
    forecasts = read(files["forecasts.json"])
    if tasks.keys() != forecasts.keys() or len(tasks) != lock["slots"]:
        raise ValueError("forecast membership")
    ranks = {k: i for i, k in enumerate(sorted(tasks))}

    def one(token, answer, arm):
        return annotate(
            forecasts.pop(token), ranks[token], tasks[token] is not None, answer, arm
        )

    selected = roster("verify", work)
    seed = (work / "seed").read_bytes()
    order = sorted(selected, key=lambda k: enroll.key(seed, "queue/" + k))
    rows = []
    for i, (k, a) in enumerate(zip(selected, read(work / "answers.json"), strict=True)):
        if a["tokens"] != {
            arm: enroll.key(seed, f"token/{arm}/{k}") for arm in ARMS
        } or a["rotation"] != order.index(k) % len(ARMS):
            raise ValueError("assignment changed")
        lo, hi = BANDS[i % 4]
        if not lo <= a["n"] <= hi or a["timing"] != (i // 4) % 2:
            raise ValueError("wrong band")
        rows.append(
            {
                "n": a["n"],
                "timing": a["timing"],
                "rotation": a["rotation"],
                "arms": {arm: one(a["tokens"][arm], a, arm) for arm in ARMS},
            }
        )
    for token, a in sorted(read(physical / "key.json").items()):
        rows.append({"group": a["group"], "track": one(token, a, "reference")})
    if forecasts:
        raise ValueError("unused track")
    tally(rows)
    with PUBLIC.open("x") as f:
        for row in rows:
            print(
                json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False),
                file=f,
            )


def pick(t, m):
    return t["pick"][m] if "pick" in t else None


def result(t, m):
    j = pick(t, m)
    return t["checks"][str(j)] if j is not None else {}


def accepted(t, m):
    return result(t, m).get("flags") == []


def calls(t, m):
    return "margin" in result(t, m)


def correct(row, arm, m):
    t = row["arms"][arm]
    if not accepted(t, m) or pick(t, m) not in t["clock"]:
        return False
    if arm == "long":
        return True
    return calls(t, m) and result(t, m)["n"] == row["n"] and result(t, m)["short"]


def paired(rows):
    tally = Counter((correct(r, "faint", 0), correct(r, "faint", 1)) for r in rows)
    harm = lambda r, m: any(calls(r["arms"][a], m) for a in ("pure", "variable"))
    return {
        "N": len(rows),
        "wins": tally[False, True],
        "losses": tally[True, False],
        "both": tally[True, True],
        "neither": tally[False, False],
        "complete_controls": sum(
            all("pick" in r["arms"][a] for a in ("pure", "variable")) for r in rows
        ),
        "harm": sum(harm(r, 1) for r in rows),
        "baseline_harm": sum(harm(r, 0) for r in rows),
        "baseline_long": sum(correct(r, "long", 0) for r in rows),
        "long_loss": sum(
            correct(r, "long", 0) and not correct(r, "long", 1) for r in rows
        ),
        "long_gain": sum(
            correct(r, "long", 1) and not correct(r, "long", 0) for r in rows
        ),
        "long_extra_change": sum(
            calls(r["arms"]["long"], 1) - calls(r["arms"]["long"], 0) for r in rows
        ),
        "strong_change": sum(
            correct(r, "strong", 1) - correct(r, "strong", 0) for r in rows
        ),
    }


def summary(rows, arm):
    tracks = [r["arms"][arm] for r in rows]
    used = [t for t in tracks if "pick" in t]
    out = {
        "inputs": sum(t.get("present", True) for t in tracks),
        "searched": len(used),
        "trials": sum(t["trials"] for t in used),
        "compared": sum(bool(t["eligible"]) for t in used),
        "switches": sum(pick(t, 0) != pick(t, 1) for t in used),
    }
    if arm != "untouched":
        out.update(
            any_peak=sum(t["peak"] for t in used),
            any_refined_period=sum(bool(t["period"]) for t in used),
            any_refined_clock=sum(bool(t["clock"]) for t in used),
            clock_compared=sum(
                bool(set(t["eligible"]) & set(t["clock"])) for t in used
            ),
        )
    for m, name in enumerate(POLICIES):
        info = {
            "accepted": sum(accepted(t, m) for t in used),
            "raw_extra": sum(result(t, m).get("extra", False) for t in used),
            "sent": sum(calls(t, m) for t in used),
            "flags": dict(Counter(f for t in used for f in result(t, m)["flags"])),
        }
        if arm != "untouched":
            info.update(
                period=sum(pick(t, m) in t["period"] for t in used),
                clock=sum(pick(t, m) in t["clock"] for t in used),
                accepted_clock=sum(
                    accepted(t, m) and pick(t, m) in t["clock"] for t in used
                ),
            )
        if arm not in ("untouched", "long"):
            info["other_multiple"] = sum(pick(t, m) in t["multiple"] for t in used)
        if arm in ("faint", "strong"):
            info["correct"] = sum(correct(r, arm, m) for r in rows)
        out[name] = info
    return out


def queue(rows, cap):
    out = {}
    for m, name in enumerate(POLICIES):
        total = Counter()
        rounds = []
        seen = set()
        for j in range(len(ARMS)):
            candidates = []
            for row in rows:
                arm = ARMS[(row["rotation"] + j) % len(ARMS)]
                t = row["arms"][arm]
                seen.add(t["tie"])
                if calls(t, m):
                    candidates.append((-result(t, m)["margin"], t["tie"], row, arm))
            counts = Counter()
            for i, (_, _, r, a) in enumerate(sorted(candidates)):
                if i >= cap:
                    counts["overflow_" + a] += 1
                elif a in ("faint", "strong") and correct(r, a, m):
                    counts["correct_" + a] += 1
                elif a in ("untouched", "offset"):
                    counts["unlabelled_" + a] += 1
                else:
                    counts["off_target"] += 1
                    counts["off_" + a] += 1
            counts["used"] = min(len(candidates), cap)
            rounds.append(dict(counts))
            total.update(counts)
        if len(seen) != N * len(ARMS):
            raise ValueError("queue membership")
        out[name] = {
            **total,
            **{k: total[k] for k in ("correct_faint", "correct_strong", "off_target")},
            "rounds": rounds,
            "slots": cap * len(ARMS),
        }
    return out


def references(rows):
    out = {}
    for group, count in read(HERE / "references.json")["counts"].items():
        tracks = [r["track"] for r in rows if r["group"] == group]
        if len(tracks) != count:
            raise ValueError("reference group changed")

        def hit(t, m):
            return accepted(t, m) and pick(t, m) in t["period"]

        out[group] = {
            "preservation_tested": any(hit(t, 0) for t in tracks),
            "enrolled": count,
            "inputs": sum(t.get("present", True) for t in tracks),
            "searched": sum("pick" in t for t in tracks),
            "any_period": sum(bool(t.get("period")) for t in tracks),
            "switched": sum(pick(t, 0) != pick(t, 1) for t in tracks),
            "lost": sum(hit(t, 0) and not hit(t, 1) for t in tracks),
            "gained": sum(hit(t, 1) and not hit(t, 0) for t in tracks),
        }
        for m, name in enumerate(POLICIES):
            out[group][name] = {
                "matched": sum(pick(t, m) in t.get("period", []) for t in tracks),
                "accepted_match": sum(hit(t, m) for t in tracks),
                "extra": sum(calls(t, m) for t in tracks),
            }
    return out


def tally(all_rows):
    rows = [r for r in all_rows if "arms" in r]
    extra = [r for r in all_rows if "group" in r]
    if len(rows) != N or len(extra) != sum(
        read(HERE / "references.json")["counts"].values()
    ):
        raise ValueError("wrong cohort")
    strata = {}
    for a, b in BANDS:
        for timing in [0, 1]:
            part = [r for r in rows if a <= r["n"] <= b and r["timing"] == timing]
            if len(part) != 48:
                raise ValueError("imbalanced draw")
            strata[f"{a}-{b}-timing{timing}"] = paired(part)
    trial = paired(rows)
    controls = references(extra)
    budget = queue(rows, CAP)
    return {
        "paired": trial,
        "strata": strata,
        "references": controls,
        "arms": {a: summary(rows, a) for a in ARMS},
        "budget": budget,
        "stress": queue(rows, STRESS),
        "decision": verdict(trial, budget, controls),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reveal", type=Path)
    args = parser.parse_args()
    if args.reveal:
        reveal(args.reveal.resolve())
    with PUBLIC.open() as f:
        print(
            json.dumps(
                tally([json.loads(line) for line in f]),
                indent=2,
                sort_keys=True,
                allow_nan=False,
            )
        )
