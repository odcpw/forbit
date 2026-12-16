"""Replay all signed contrast decisions and the matched-sector safeguard."""

import hashlib
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRIALS = ("primary", "shift", "skipped", "reverse")


def vote(record, trial):
    x = record["scores"].get(trial)
    if x is None or len(x[2]) < 3:
        return None
    _stable, capacity, delta = x
    if capacity < 0 or not all(-capacity <= z <= capacity for z in delta):
        raise ValueError("invalid loss")
    total = sum(delta)
    safe = (
        1
        if total - max(delta) - capacity > 0
        else -1
        if total - min(delta) + capacity < 0
        else 0
    )
    return int(total > 0) - int(total < 0), safe


def tally(rows):
    result = {}
    for trial in TRIALS:
        v = [r for r in rows if vote(r, trial) is not None]
        stats = [vote(r, trial) for r in v]
        result[trial] = {
            "trained": sum(
                ("primary" if trial == "reverse" else trial) in r["training"]
                for r in rows
            ),
            "usable": len(v),
            "ordinary": [sum(a == s for a, b in stats) for s in (1, -1, 0)],
            "robust": [sum(b == s for a, b in stats) for s in (1, -1, 0)],
            "stable": sum(r["scores"][trial][0] for r in v),
            "stable_positive": sum(
                r["scores"][trial][0] and vote(r, trial)[1] > 0 for r in v
            ),
        }
    return {
        "states": dict(Counter(r["state"] for r in rows)),
        "total": len(rows),
        "votes": result,
    }


def matched(rows, rival):
    both = [r for r in rows if all(vote(r, t) for t in ("primary", rival))]
    by = Counter()
    wins = Counter()
    for r in both:
        p = vote(r, "primary")[1] > 0
        q = vote(r, rival)[1] > 0
        wins[
            "both" if p and q else "primary" if p else "rival" if q else "neither"
        ] += 1
        by[r["sector"]] += int(p) - int(q)
    net = wins["primary"] - wins["rival"]
    return {
        "hosts": len(both),
        "counts": dict(wins),
        "sectors": len(by),
        "net": net,
        "worst_omission": min((net - x for x in by.values()), default=0),
    }


def report(data):
    lock = (HERE / "lock.json").read_bytes()
    if hashlib.sha256(lock).hexdigest() != data["lock"]:
        raise ValueError("incorrect commitment")
    for name, sha in json.loads(lock)["code"].items():
        if hashlib.sha256((HERE.parents[2] / name).read_bytes()).hexdigest() != sha:
            raise ValueError("changed source")
    rows = data["rows"]
    if (
        len(rows) != 179
        or sum(r["sector"] is not None for r in rows) != json.loads(lock)["eligible"]
    ):
        raise ValueError("enrollment mismatch")
    for r in rows:
        if set(r["scores"]) != (
            set(r["training"]) | ({"reverse"} if "primary" in r["training"] else set())
            if r["state"] == "observed"
            else set()
        ):
            raise ValueError("changed trial")
    checks = {t: matched(rows, t) for t in ("reverse", "shift")}
    return {
        "all": tally(rows),
        "groups": {
            g: tally([r for r in rows if r["group"] == g])
            for g in sorted({r["group"] for r in rows})
        },
        "next": tally([r for r in rows if r["gap"] == 1]),
        "after_gap": tally([r for r in rows if r["gap"] and r["gap"] > 1]),
        "matched": checks,
        "stop": any(x["net"] <= 0 or x["worst_omission"] <= 0 for x in checks.values()),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            report(json.loads((HERE / "votes.json").read_bytes())),
            sort_keys=True,
            indent=2,
        )
    )
