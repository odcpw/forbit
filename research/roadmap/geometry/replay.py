"""Reveal once after the public commitment. Recompute both comparisons offline."""

import argparse
import json
import math
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT), str(ROOT.parent / "detuning")]
import results
from forecast import proposals
from protocol import ALL, HERE, LOCK, scope, settings
from results import assess, decision

OLD_TALLY = decision.summarize
OLD_ANNOTATE = assess.annotate
PUBLIC = HERE / "votes.jsonl"


def winner(record):
    ranked = [c for c in record["candidates"] if c[2] is not None]
    top = max(ranked, key=lambda c: c[2], default=None)
    fit = record["fit"]
    if (None if top is None else top[2]) != fit["rank"]:
        raise ValueError("unverified nomination")
    if (
        type(fit["covered"]) is not bool
        or type(fit["flag"]) is not bool
        or (fit["flag"] and not fit["covered"])
        or (fit["covered"] and top is None)
    ):
        raise ValueError("invalid profile")
    return top


def aligned(p, a, period, epoch):
    if abs(period / a["p"] - 1) > 0.0002:
        return False
    low, high = p["span"]
    ends = math.ceil((low - a["h"]) / a["p"]), math.floor((high - a["h"]) / a["p"])
    return all(
        abs(math.remainder(a["h"] + i * a["p"] - epoch, period)) <= a["width"] / 2
        for i in ends
    )


def annotate(p, tie, present, a, arm):
    t = OLD_ANNOTATE(p, tie, present, a, arm)
    if p is None:
        return t
    record = p["rivals"]["geometry"]
    top = winner(record)
    bank = list(proposals(p["refits"]))
    if [item[:2] for item in record["candidates"]] != [[i, f] for i, f, _ in bank]:
        raise ValueError("different opportunity set")
    if a.get("group", "").split("/")[0] not in ("twins", "shoulder"):
        return t
    fit = record["fit"]
    exact = False
    if top:
        i, factor, _ = top
        base = p["refits"][i]
        d = base["duration"]
        period = base["period"] * factor + d * fit["d_period"]
        epoch = base["epoch"] + d * fit["d_epoch"] + fit["parity"] * period / 2
        exact = aligned(p, a, period, epoch)
    t["match"][str(t["pick"][1])]["geometry"] = {
        "available": any(abs(f["period"] / a["p"] - 1) <= 0.0002 for _, _, f in bank),
        "aligned": exact,
    }
    return t


def strip(t):
    if "pick" not in t:
        return t
    return dict(t, rivals={k: v for k, v in t["rivals"].items() if k != "geometry"})


def record(t):
    return t["rivals"]["geometry"] if "pick" in t else None


def flags(t):
    x = record(t)
    return (
        bool(x and t["rivals"].get("ratio", {}).get("resolved")),
        bool(x and x["fit"]["flag"]),
    )


def events(group):
    out = Counter()
    for t in group:
        x = record(t)
        out["assigned"] += 1
        out["inputs"] += int(t.get("present", True))
        out["searched"] += int(x is not None)
        top = winner(x) if x else None
        a, b = flags(t)
        out["prior"] += int(a)
        out["nominated"] += int(top is not None)
        out["covered"] += int(bool(x and x["fit"]["covered"]))
        out["flagged"] += int(b)
        if b:
            out[{1: "direct", 0.5: "halved", 2: "doubled"}[top[1]]] += 1
    return dict(out)


def detail(t):
    if "pick" not in t:
        return False, False, False, False, False
    m = decision.label(t)
    prior, current = flags(t)
    return (
        prior and m["aligned"],
        current and m["geometry"]["aligned"],
        prior and not m["aligned"],
        current and not m["geometry"]["aligned"],
        m["geometry"]["available"],
    )


def paired(groups):
    totals = Counter()
    for twin, shoulder in zip(groups["twins"], groups["shoulder"], strict=True):
        a, b, wrong, miss, available = detail(shoulder)
        old, new = flags(twin)
        harm = (a and not b) or (new and not old) or (miss and not wrong)
        totals.update(
            complete=int("pick" in twin and "pick" in shoulder),
            wins=int(b and not a and not harm),
            losses=int(harm),
            gain=int(b and not a),
            lost=int(a and not b),
            both=int(a and b),
            prior=int(a),
            correct=int(b),
            prior_wrong=int(wrong),
            wrong=int(miss),
            period_available=int(available),
        )
    w, l = totals["wins"], totals["losses"]
    return dict(
        totals,
        log_e=w * math.log(1.5) + l * math.log(0.5),
        net_interval=decision.increment.interval(w, l),
    )


def summarize(rows, real, extra):
    groups = {a: [r["arms"][a] for r in rows] for a in results.compare.ARMS}
    for name in ALL:
        groups[name] = [None] * len(rows)
    for r in extra:
        name, i = r["group"].split("/")
        if groups[name][int(i)] is not None:
            raise ValueError("duplicate intervention")
        groups[name][int(i)] = r["track"]
    groups["references"] = [r["track"] for r in real]
    if len(rows) != 384 or any(None in g for g in groups.values()):
        raise ValueError("incomplete design")
    arms = {a: events(g) for a, g in groups.items()}
    contrast = paired(groups)

    def burden(names):
        cases = list(zip(*(groups[n] for n in names), strict=True))
        return {
            "complete": sum(all("pick" in t for t in case) for case in cases),
            **{
                name: sum(any(flags(t)[j] for t in case) for case in cases)
                for j, name in enumerate(("prior", "current"))
            },
        }

    ordinary = burden(("pure", "variable"))
    stress = burden(("alternating", "overlap", "wave", "drift"))
    checks = {
        "coverage": min(
            ordinary["complete"],
            contrast["complete"],
            stress["complete"],
            arms["shifted"]["searched"],
        )
        >= 359,
        "evidence": contrast["log_e"] >= math.log(40),
        "additional_correct": contrast["correct"] - contrast["prior"] >= 20,
        "shifted": arms["shifted"]["flagged"] <= 2,
        "twins": arms["twins"]["flagged"] <= 2,
        "ordinary": ordinary["current"] <= 2,
        "wrong_clocks": contrast["wrong"] <= 2,
        "stress": stress["current"] <= stress["prior"],
    }

    def clean(items):
        return [dict(row, track=strip(row["track"])) for row in items]

    previous = OLD_TALLY(
        [dict(r, arms={a: strip(t) for a, t in r["arms"].items()}) for r in rows],
        clean(real),
        clean([r for r in extra if not r["group"].startswith("shifted/")]),
    )
    if (
        contrast["prior"]
        != previous["paired_extras"]["shoulder"]["two_to_one"]["resolved_aligned"]
    ):
        raise ValueError("reference mismatch")
    return {
        "legacy": previous,
        "arms": arms,
        "paired": contrast,
        "ordinary": ordinary,
        "stress": stress,
        "checks": checks,
        "research_pass": all(checks.values()),
        "promoted": False,
    }


def run(work=None):
    with (
        settings(results, ROOT=HERE, PUBLIC=PUBLIC, LOCK=LOCK, scope=scope),
        settings(results.pairs, ALL=ALL),
        settings(assess, annotate=annotate),
        settings(decision, HERE=HERE, summarize=summarize),
    ):
        return results.run(work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reveal", type=Path)
    print(
        json.dumps(
            run(parser.parse_args().reveal), indent=2, sort_keys=True, allow_nan=False
        )
    )
