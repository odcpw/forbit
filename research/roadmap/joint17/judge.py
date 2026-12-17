"""One-time private join after sealing. Public recount uses anonymous outcomes only."""

import argparse
import json
import math
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from enroll import read, verify, write
from inject import ARMS, BANDS
from integrity import HERE, check, sha
from power import N, verdict

METHODS = ("prior", "joint")


def compress(v):
    return {
        k: None if x is None else [x["n"], x["short"], x["extra"]] for k, x in v.items()
    }


def record(answer, prediction):
    if prediction is None:
        return None
    p, h, w = answer["p"], answer["h"], answer["width"]
    found = prediction["found"]
    entry = {"known": compress(prediction["known"]), "found": None}
    if not found:
        return entry
    best, epoch, _ = found["clock"]
    lower, upper = found["span"]
    ends = (math.ceil((lower - h) / p), math.floor((upper - h) / p))

    def phase(cycle):
        return abs(math.remainder(h + cycle * p - epoch, best))

    spacing = p / answer["n"]
    j = max(1, round(best / spacing))
    close = abs(best / p - 1) <= 0.0002
    entry["found"] = {
        "peak": any(abs(x / p - 1) <= 0.0002 for x in found["peaks"]),
        "period": close,
        "clock": close and max(map(phase, ends)) <= w / 2,
        "multiple": not close and abs(best / (j * spacing) - 1) <= 0.0002,
        "accepted": not found["flags"],
        "flags": found["flags"],
        "trials": found["trials"],
        "pred": compress(found["forecasts"]),
    }
    return entry


def reveal(w):
    check()
    chosen = verify(w)
    packet = w / "packet"
    seal = read(HERE / "seal.json")
    receipt = read(packet / "receipt.json")
    if seal != {
        "predictions": sha(w / "predictions.json"),
        "receipt": sha(packet / "receipt.json"),
    } or receipt != {
        "answers": sha(w / "answers.json"),
        "tasks": sha(packet / "tasks.json"),
        "inputs": sha(w / "acquisition.json"),
        "lock": sha(HERE / "lock.json"),
    }:
        raise ValueError("unsealed predictions or key")
    forecast = read(w / "predictions.json")
    if forecast.keys() != read(packet / "tasks.json").keys():
        raise ValueError("wrong prediction keys")
    votes = []
    for i, (answer, _) in enumerate(zip(read(w / "answers.json"), chosen, strict=True)):
        if answer["timing"] != (i // 4) % 2 or set(answer["tokens"]) != set(ARMS):
            raise ValueError("bad intervention")
        arms = {
            arm: record(answer, forecast.pop(answer["tokens"][arm])) for arm in ARMS
        }
        votes.append({"n": answer["n"], "timing": answer["timing"], "arms": arms})
    if forecast:
        raise ValueError("unpaired tasks")
    tally(votes)
    write(HERE / "votes.json", votes)


def vote(row, arm, method, route="known"):
    x = row["arms"][arm]
    if x is None:
        return None
    if route == "known":
        return x["known"][method]
    found = x["found"]
    if not found or (route == "accepted" and not found["accepted"]):
        return None
    return found["pred"][method]


def success(row, method, route="known", signal="faint"):
    for arm, want in [("pure", False), (signal, True)]:
        if vote(row, arm, method, route) != [row["n"], True, want]:
            return False
        if route != "known" and not row["arms"][arm]["found"]["clock"]:
            return False
    return True


def paired(rows):
    pair = Counter((success(x, "prior"), success(x, "joint")) for x in rows)
    methods = {}
    for method in METHODS:
        supported = sum(
            all(vote(x, a, method) is not None for a in ("pure", "faint")) for x in rows
        )
        harm = sum(bool((vote(x, "pure", method) or [False])[-1]) for x in rows)
        methods[method] = {
            "supported": supported,
            "pure_false": harm,
            "faint": sum(success(x, method) for x in rows),
            "strong": sum(success(x, method, signal="strong") for x in rows),
            "scan": sum(success(x, method, "scan") for x in rows),
            "accepted": sum(success(x, method, "accepted") for x in rows),
        }
    return {
        "N": len(rows),
        "methods": methods,
        "wins": pair[False, True],
        "losses": pair[True, False],
        "both": pair[True, True],
        "neither": pair[False, False],
    }


def pipeline(rows, arm):
    present = [x for x in rows if x["arms"][arm] is not None]
    seen = [x for x in present if x["arms"][arm]["found"] is not None]
    results = [x["arms"][arm]["found"] for x in seen]
    accepted = [f for f in results if f["accepted"]]
    flags = Counter(k for f in results for k in f["flags"])
    data = {
        "input": len(present),
        "searched": len(seen),
        "period_trials": sum(f["trials"] for f in results),
        "flags": dict(flags),
        "accepted": len(accepted),
        "routes": {},
    }
    if arm != "untouched":
        data.update(
            {k: sum(f[k] for f in results) for k in ("peak", "period", "clock")}
        )
        data["accepted_clock"] = sum(f["clock"] for f in accepted)
        if arm != "long":
            data["other_multiple"] = sum(f["multiple"] for f in results)
    for route in ("known", "scan", "accepted"):
        data["routes"][route] = {}
        for method in METHODS:
            calls = [
                (x, v) for x in rows if (v := vote(x, arm, method, route)) is not None
            ]
            out = {
                "support": len(calls),
                "short": sum(v[1] for x, v in calls),
                "extra": sum(v[2] for x, v in calls),
            }
            if arm in ("pure", "faint", "strong", "variable"):
                right = [
                    v
                    for x, v in calls
                    if v[0] == x["n"]
                    and (route == "known" or x["arms"][arm]["found"]["clock"])
                ]
                out["right_divisor"] = len(right)
                out["right_short"] = sum(v[1] for v in right)
                out["right_extra"] = sum(v[2] for v in right)
            data["routes"][route][method] = out
    return data


def tally(rows):
    table = paired(rows)
    if len(rows) != N:
        raise ValueError("incomplete cohort")
    strata = {}
    for a, b in BANDS:
        for jitter in (0, 1):
            part = [x for x in rows if a <= x["n"] <= b and x["timing"] == jitter]
            if len(part) != 48:
                raise ValueError("unbalanced group")
            strata[f"{a}-{b}-timing{jitter}"] = paired(part)
    primary = table["methods"]["joint"]
    status = verdict(
        primary["supported"],
        primary["faint"],
        primary["pure_false"],
        table["wins"],
        table["losses"],
    )
    return {
        "primary": table,
        "decision": status,
        "strata": strata,
        "arms": {arm: pipeline(rows, arm) for arm in ARMS},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reveal", type=Path)
    args = parser.parse_args()
    if args.reveal:
        reveal(args.reveal.resolve())
    print(
        json.dumps(
            tally(read(HERE / "votes.json")), sort_keys=True, indent=2, allow_nan=False
        )
    )
