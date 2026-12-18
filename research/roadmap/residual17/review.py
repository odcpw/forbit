"""Recount the retired paired trial by patching only the changed anonymous cards."""

import json
import sys
from collections import Counter
from math import log
from pathlib import Path

import numpy as np
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "lattice")]
import allocation
import recount
from evaluate import ARMS, calls, correct, result

from retired import PANELS, checked, digest, panel, read, require

SIX = ("short", "parity", "background", "coverage", "ephemeris", "physical")


def original(name):
    root = HERE.parent / name
    join = read(root / "join.json")
    data = (root / "votes.jsonl").read_bytes()
    require(digest(data) == join["votes"], "prior votes")
    require(digest((root / "seal.json").read_bytes()) == join["seal"], "prior seal")
    rows = [r for r in map(json.loads, data.splitlines()) if "arms" in r]
    require(len(rows) == 384, "wrong panel size")
    return rows


def join(name, root, work, fixed):
    tasks, pred, receipt = panel(name, root)
    answers = checked(root / "answers.json", receipt["answers"])
    refs = checked(root / "real/key.json", receipt["reference_key"])
    rows = original(name)
    info = read(work / (name + ".json"))
    rank = {token: i for i, token in enumerate(sorted(tasks))}
    require(
        info.keys()
        == {
            k
            for k, r in pred.items()
            if r
            and r["info"]["reason"] == "unsupported_train"
            and r["info"]["step"] is None
        },
        "early eligibility",
    )
    require(fixed.keys() == {k for k, v in info.items() if v[0]}, "missing rechecks")
    for k, change in fixed.items():
        r = pred[k]
        require(change["incumbent"] == r["outcomes"][str(r["winners"][1])], "incumbent")
        require(
            all(change["clock"][key] == value for key, value in info[k][0].items()),
            "proposal",
        )
    # Only the seven shared arms can enter the queue. Keep the independent
    # references and additional stress tests out of its denominator.
    labels = {k: "reference" for k in refs}
    if "challenges" in receipt:
        challenges = checked(root / "challenges.json", receipt["challenges"])
        labels.update({k: v["group"].split("/")[0] for k, v in challenges.items()})
    changes = {}
    for row, a in zip(rows, answers, strict=True):
        require((row["n"], row["rotation"]) == (a["n"], a["rotation"]), "order")
        for arm, k in a["tokens"].items():
            require(row["arms"][arm]["tie"] == rank[k] and k not in labels, "arm")
            labels[k] = arm
            if k not in fixed:
                continue
            r, change = pred[k], fixed[k]
            j = len(r["refits"])
            updated = dict(
                r,
                winners=[r["winners"][1], j],
                refits=r["refits"] + [change["clock"]],
                outcomes={**r["outcomes"], str(j): change["decision"]},
            )
            card = recount.annotate(updated, rank[k], True, a, arm)
            changes[str(rank[k])] = {
                "check": card["checks"][str(j)],
                "agrees": j in card.get("clock", []),
                "existing": change["clock"]["period"]
                in [v["period"] for v in r["refits"][:6]],
                "holds": change["holds"],
            }
    require(labels.keys() == tasks.keys(), "assignment coverage")
    extra = {}
    for label in sorted(set(labels.values()) - set(ARMS)):
        pairs = []
        for k, arm in labels.items():
            if label != arm:
                continue
            prior = pred[k]
            if not prior:
                pairs.append([False] * 4)
                continue

            def active(check):
                return bool(
                    not check["flags"] and check["fit"] and check["fit"]["extra"]
                )

            old = active(prior["outcomes"][str(prior["winners"][1])])
            old_guarded = (
                name in PANELS[2:]
                and old
                and not any(prior["rivals"][test]["hold"] for test in SIX)
            )
            new, new_guarded = old, old_guarded
            if k in fixed:
                new = active(fixed[k]["decision"])
                new_guarded = (
                    name in PANELS[2:]
                    and new
                    and not any(fixed[k]["holds"][test] for test in SIX)
                )
            pairs.append([old, new, old_guarded, new_guarded])
        extra[label] = {"n": len(pairs), "raw": contrast(pairs, lambda r, m: r[m])}
        if name in PANELS[2:]:
            extra[label]["guarded"] = contrast(pairs, lambda r, m: r[m + 2])
    return {
        "extra": extra,
        "changes": changes,
        "attempted": len(info),
        "changed": len(fixed),
        "attempted_by_arm": Counter(labels[k] for k in info),
        "changed_by_arm": Counter(labels[k] for k in fixed),
    }


def pair(old, change, guarded):
    if "pick" not in old:
        require(change is None, "switch on missing star")
        return old
    prior = result(old, 1)
    new = change["check"] if change else prior
    a = old["pick"][1] in old.get("clock", [])
    b = change["agrees"] if change else a
    card = {
        "pick": [0, 1],
        "tie": old["tie"],
        "clock": [j for j, ok in enumerate((a, b)) if ok],
        "checks": {"0": prior.copy(), "1": new.copy()},
    }
    if guarded:
        for j in ("0", "1"):
            curr = card["checks"][j]
            if "margin" in curr:
                if j == "1" and change:
                    hold = any(change["holds"][k] for k in SIX)
                else:
                    hold = any(old["rivals"][k]["hold"] for k in SIX)
                if hold:
                    del curr["margin"]
    return card


def together(rows, changes, guarded):
    unused = dict(changes)
    out = []
    for row in rows:
        arms = {
            arm: pair(t, unused.pop(str(t["tie"]), None), guarded)
            for arm, t in row["arms"].items()
        }
        out.append(dict(row, arms=arms))
    require(not unused, "unused cards")
    return out


def contrast(rows, value):
    c = Counter((bool(value(row, 0)), bool(value(row, 1))) for row in rows)
    return {
        "before": c[True, False] + c[True, True],
        "after": c[False, True] + c[True, True],
        "gains": c[False, True],
        "losses": c[True, False],
    }


def counts(rows):
    out = {"n": len(rows)}
    for arm in ("faint", "strong", "long"):
        out[arm] = contrast(rows, lambda r, m, arm=arm: correct(r, arm, m))
        if arm != "long":
            out[arm + "_wrong"] = contrast(
                rows,
                lambda r, m, arm=arm: (
                    calls(r["arms"][arm], m) and not correct(r, arm, m)
                ),
            )
    for label, arms in (
        ("ordinary", ("pure", "variable")),
        ("untouched", ("untouched",)),
        ("long_extra", ("long",)),
        ("offset", ("offset",)),
    ):
        out[label] = contrast(
            rows, lambda r, m, arms=arms: any(calls(r["arms"][a], m) for a in arms)
        )
    return out


def queues(rows):
    rounds = [allocation.orders(rows, j) for j in range(len(ARMS))]
    out = {}
    for cap in (40, 32):
        slots = allocation.total(rounds, cap, None)
        a, b = slots[1], slots[3]
        require(len(a) == len(b), "unequal reviews")
        out[str(cap)] = {
            "slots": len(a),
            "before": allocation.counts(a),
            "after": allocation.counts(b),
            "substituted": len(set(b) - set(a)),
        }
    return out


def power(n, win, loss):
    """Fixed sample, independent hosts, one sign bet on discordant pairs only."""
    if win == 0:
        return 0.0
    k = np.arange(n + 1)
    required = np.ceil((log(40) + k * log(2)) / log(3))
    return float(
        binom.pmf(k, n, win + loss) @ binom.sf(required - 1, k, win / (win + loss))
    )


def tally(records):
    pool = []
    out = {}
    for name in PANELS:
        changes = records[name]["changes"]
        original_rows = original(name)
        raw = together(original_rows, changes, False)
        guarded = together(original_rows, changes, True) if name in PANELS[2:] else None
        if name == "geometry":
            out["training"] = counts(raw[:100])
            raw, guarded = raw[100:], guarded[100:]
        result = {"paired": counts(raw)}
        if guarded:
            result["six_checks"] = counts(guarded)
        if name != "geometry":
            result["reviews"] = queues(raw)
            if guarded:
                result["guarded_reviews"] = queues(guarded)
        pool += raw
        out[name] = result

    out["pooled"] = counts(pool)
    out["reviews"] = {}
    for cap in ("40", "32"):
        cells = [out[k]["reviews"][cap] for k in PANELS[:-1]]
        out["reviews"][cap] = {
            "slots": sum(c["slots"] for c in cells),
            "substituted": sum(c["substituted"] for c in cells),
            **{
                side: {k: sum(c[side][k] for c in cells) for k in cells[0][side]}
                for side in ("before", "after")
            },
        }
    out["stress"] = {}
    for name in PANELS[2:]:
        for label, row in records[name]["extra"].items():
            if label == "reference":
                continue
            target = out["stress"].setdefault(label, Counter())
            target["n"] += row["n"]
            target.update(row["guarded"])

    rates = out["pooled"]["faint"]
    w, loss = (rates[k] / len(pool) for k in ("gains", "losses"))
    out["planning"] = {
        str(n): {
            "observed": round(power(n, w, loss), 6),
            "half_gain": round(power(n, w / 2, loss), 6),
            "added_loss": round(power(n, w, loss + 1 / 384), 6),
        }
        for n in (384, 768, 1152, 1536, 2304, 3072, 4608)
    }
    return out


if __name__ == "__main__":
    if len(sys.argv) == 1:
        print(json.dumps(tally(read(HERE / "changes.json")), sort_keys=True, indent=2))
    else:
        work = Path(sys.argv[1])
        fixed = read(work.parent / "fixedout.json")
        records = {
            name: join(name, Path(root), work, fixed[name])
            for name, root in zip(PANELS, sys.argv[2:], strict=True)
        }
        tally(records)
        with (HERE / "changes.json").open("x") as f:
            json.dump(records, f, sort_keys=True, allow_nan=False)
