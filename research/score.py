"""Recompute paired period and detection metrics using the standard library."""

import json
from math import comb
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
GROUPS = [ROOT, ROOT / "repeat"]
METHODS = ["station", "filtered", "gtls", "matched"]


def exact(wins, losses):
    """Two-sided exact McNemar test conditional on discordant pairs."""
    n = wins + losses
    return min(1, 2 * sum(comb(n, i) for i in range(min(wins, losses) + 1)) / 2**n)


def compare(a, b, field):
    wins = sum(x[field] and not y[field] for x, y in zip(a, b, strict=True))
    losses = sum(y[field] and not x[field] for x, y in zip(a, b, strict=True))
    print(
        f"{field:>12}  wins {wins:2}  losses {losses:2}  exact p {exact(wins, losses):.4g}"
    )


def load(group, name):
    f = group / (name + ".jsonl")
    rows = [json.loads(line) for line in f.read_text().splitlines()]
    assert len(rows) == 32 and [r["kic"] for r in rows] == [
        x["kic"] for x in json.loads((group / "targets.json").read_text())
    ]
    return rows


def evaluate(groups):
    data = {}
    print("Sample:", len(groups) * 32, "stars")
    for method in METHODS:
        rows = [x for folder in groups for x in load(folder, method + "-injected")]
        data[method] = rows
        assert len({x["kic"] for x in rows}) == len(rows)
        for x, reference in zip(rows, data["station"], strict=True):
            assert x["truth"] == reference["truth"]
            assert x["mode"] == "injected" and x["method"] == method

            def match(p, period=x["truth"]["period"]):
                return abs(p / period - 1) < 0.0002

            assert x["first"] == match(x["peaks"][0])
            assert x["six"] == any(match(p) for p in x["peaks"])
            assert x["recovered"] == (
                match(x["fit"]["period"]) and not x["fit"]["flags"]
            )
        hits = sum(r["recovered"] for r in rows)
        accepted = sum(r["accepted"] for r in rows)
        neg = "n/a"
        if method != "matched":
            controls = [
                x for folder in groups for x in load(folder, method + "-inverted")
            ]
            assert all(x["mode"] == "inverted" and not x["truth"] for x in controls)
            neg = str(sum(x["accepted"] for x in controls))
        print(
            f"{method:>10}  first {sum(x['first'] for x in rows):2}  six {sum(x['six'] for x in rows):2}  recovered {hits:2}  other periods accepted {accepted - hits:2}  inverted accepted {neg}"
        )
        print(
            f"            median search {median(x['search_s'] for x in rows):.4f} s  median incl. vet {median(x['search_s'] + x['fit_s'] for x in rows):.4f} s  median trials {median(x['trials'] for x in rows)}"
        )
        print(
            "            by area (ppm)",
            {
                d: sum(r["recovered"] for r in rows if r["truth"]["area_ppm"] == d)
                for d in (100, 250, 500, 1000)
            },
        )
    compare(data["station"], data["gtls"], "recovered")
    for m in ("station", "filtered"):
        a, b = data[m], data["gtls"]
        for scope in ("search", "with_vetting"):

            def duration(x, kind=scope):
                return x["search_s"] + (x["fit_s"] if kind == "with_vetting" else 0)

            print(
                m,
                scope,
                "ratio of medians vs GTLS",
                round(median(map(duration, b)) / median(map(duration, a)), 3),
            )
    for other in ["station", "gtls", "matched"]:
        a, b = data["filtered"], data[other]
        ratios = [y["search_s"] / x["search_s"] for x, y in zip(a, b)]
        print(
            "filtered vs", other, "median paired speed ratio", round(median(ratios), 2)
        )
        compare(a, b, "first")
        compare(a, b, "recovered")
    for mode in ["injected", "inverted"]:
        extra = [x for folder in groups for x in load(folder, "conditional-" + mode)]
        print(
            mode,
            "current two passes + optional third",
            "correct",
            sum(x["current_correct"] for x in extra),
            "+",
            sum(x["extra_correct"] for x in extra),
            "accepted",
            sum(x["current_pass"] for x in extra),
            "+",
            sum(x["extra_pass"] for x in extra),
        )
    print()


if __name__ == "__main__":
    for group in GROUPS:
        evaluate([group])
    evaluate(GROUPS)
    known = [
        json.loads(line) for line in (ROOT / "catalogue.jsonl").read_text().splitlines()
    ]
    for method in ("station", "filtered", "gtls"):
        sample = [x for x in known if x["method"] == method]
        assert len({x["kic"] for x in sample}) == len(sample) == 15
        assert all(
            x["recovered"]
            == (
                abs(x["fit"]["period"] / x["truth"]["period"] - 1) < 0.0002
                and not x["fit"]["flags"]
            )
            for x in sample
        )
        print(
            "Withheld known periods",
            method,
            sum(r["recovered"] for r in sample),
            "/",
            len(sample),
        )
