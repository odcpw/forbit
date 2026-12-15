"""Inspect sealed evidence with Python 3.10+ and no external services."""

from pathlib import Path
import json, hashlib
from datetime import datetime
from collections import Counter
from math import dist, isfinite
import runpy

BASE = Path(__file__).resolve().parent


def read(name):
    return json.loads((BASE / "results" / (name + ".json")).read_bytes())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(valid, label):
    if not valid:
        raise ValueError(label)


def main():
    root = BASE / "results"
    lock, c, p, r, s = [
        read(n) for n in ("lock", "commit", "predictions", "reveal", "summary")
    ]
    check(
        sha(root / "lock.json")
        == "d9dcb0b2d1a05a86cdbb3485262ac5f7bc86cdf6d19323d9ca4c998078728b36",
        "lock",
    )
    for f, h in lock["code"].items():
        check(sha(BASE / f) == h, f)
    for path, node, name in (
        ("lock", c, "lock"),
        ("commit", p, "commit"),
        ("predictions", r, "predictions"),
    ):
        check(sha(root / (path + ".json")) == node[name], name)
    moments = [datetime.fromisoformat(i["utc"]) for i in [lock, c, p, r]]
    check(moments == sorted(moments), "chronology")
    key = {f: r[f] for f in ("counts", "seed", "truth")}
    digest = hashlib.sha256(
        (json.dumps(key, sort_keys=True, separators=(",", ":")) + chr(10)).encode()
    ).hexdigest()
    check(c["hidden"] == digest, "reveal")
    check(c["data"].keys() == p["pred"].keys() == r["truth"].keys(), "population")
    analyze = runpy.run_path(str(BASE / "reduce.py"))["analyze"]
    check(s == analyze(p, r, 1681), "frozen reduction")
    arms = ("circle", "east", "ensemble", "physics")
    counters = Counter()
    per_field = Counter()
    for k, truth in r["truth"].items():
        obs = c["data"][k]
        check(
            sorted(obs["order"]) == sorted(arms) == sorted(p["pred"][k]), "arm roster"
        )
        g = truth["kind"]
        field = truth["field"]
        per_field[field, g, truth["level"]] += 1
        check(bool(truth["track"]) == bool(truth["level"]), "hidden labels")
        for m, v in p["pred"][k].items():
            check(
                0 <= v["valid"] <= 1681
                and bool(v["valid"]) == (v["offset"] is not None),
                "mask",
            )
            if not v["accept"]:
                continue
            check(isfinite(v["score"]) and v["score"] >= 5.5, "score")
            if not truth["track"]:
                counters[m, g, "blank_hit"] += 1
            else:
                good = all(dist(z, v["offset"]) <= 3 for z in truth["track"])
                counters[m, g, "recovered" if good else "wrong"] += 1
    for field, row in r["counts"].items():
        for a in (0.0, 2.5, 3.5, 5.0):
            check(
                per_field[field, "catalog", a] == row["selected"] // 4
                and per_field[field, "circular", a] == 16,
                "balance",
            )
    d = json.loads((BASE / "decomposition.json").read_bytes())
    for group, rows in d.items():
        for arm, counts in rows.items():
            totals = s["groups"][group][arm]
            check(
                sum(counts.values()) == totals["planted"]
                and counts.get("recovered", 0) == totals["recovered"],
                "decomposition",
            )
    for m in arms:
        for g in ["catalog", "circular"]:
            for category in ["recovered", "wrong", "blank_hit"]:
                check(
                    counters[m, g, category] == s["groups"][g][m][category], "recount"
                )
        print(
            m,
            "catalog",
            counters[m, "catalog", "recovered"],
            "slow",
            counters[m, "circular", "recovered"],
            "CPU cases/s",
            round(s["per_cpu_second"][m]),
        )
    print(
        s["paths_per_arm"],
        "path evaluations per method",
        "failed gates",
        [k for k, v in s["gates"].items() if not v],
    )


if __name__ == "__main__":
    main()
