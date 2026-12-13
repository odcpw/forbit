"""Reproduce both frozen timing arms on CPU from the six archived GPU periods."""

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from pathlib import Path
from types import SimpleNamespace

import setuptools  # noqa: F401  (batman build compatibility)

import decision
import gpu
import period_rank
import run
import science
import screen
import transit
import wide

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT / name).read_bytes())


def verify():
    for name, expected in read("checksums.json").items():
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError("Checksum failed for " + name)


def score(data, initial, model, method):
    mask = data[4] <= 11
    params = [model[k] for k in ("period", "duration", "epoch")]
    if model != initial["best"]:
        a, b = [
            transit.estimate(transit.events(part, *params))
            for part in (data[:, mask], data[:, ~mask])
        ]
        initial = dict(best=model, training=a, holdout=b)
    # Only the local, single-process CPU replay module receives these references.
    screen.gpu = SimpleNamespace(refine=lambda *args: initial)
    screen.science = method
    v = screen.evaluate(data, None, polish=True)
    return {
        k: v[k] for k in ("period", "hours", "epoch", "flags", "training", "holdout")
    }


def passed(fit, kind, truth):
    return bool(
        not fit["flags"]
        and (
            kind not in ("CONFIRMED", "PLANET")
            or abs(fit["period"] / truth - 1) < run.TOLERANCE
        )
    )


def replay(row, cache, offline, rank=False):
    if rank and row["split"] != "development":
        raise ValueError("No selection experiments on the timing holdout")
    data = run.read(row, cache, offline)
    cases = {}
    for kind, curve, truth in run.cases(row, data):
        case = row["proposals"][kind]
        initial = gpu.refine(curve, case["peaks"])
        best = initial["best"]
        original = score(curve, initial, best, science)
        wider = score(curve, initial, best, wide)
        out = dict(
            fits=[original, wider],
            passes=[passed(f, kind, truth) for f in (original, wider)],
        )
        if rank:
            mask = curve[4] <= 11
            # The additional CPU proposal was selected on early quarters in run.baseline.
            extra = case["early_bls"]
            trials = initial["refits"][:]
            if all(abs(extra / m["period"] - 1) > 0.0001 for m in trials):
                trials.append(gpu.refine(curve, [extra])["best"])
            j = period_rank.rank(curve[:, mask], trials)
            selected = trials[j]
            alt = (
                score(curve, initial, selected, science)
                if selected != best
                else original
            )
            out.update(
                challenger=passed(alt, kind, truth),
                selection=j,
                period=alt["period"],
                flags=alt["flags"],
            )
        cases[kind] = out
    return cases


def scored(rows, results):
    matched = []
    for r in rows:
        k = r["kepid"]
        row = dict(kepid=k, group=r["koi_disposition"])
        if "excluded" in r:
            row.update(excluded=r["excluded"])
        else:
            row["cases"] = {kind: o["passes"] for kind, o in results[k].items()}
        matched.append(row)
    return matched


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--rank", action="store_true", help="Development only")
    parser.add_argument(
        "--split", choices=["development", "holdout"], default="development"
    )
    parser.add_argument("--limit", type=int)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--cache", type=Path, default=Path("kepler-cache"))
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    verify()
    if args.rank and args.split != "development":
        parser.error("Use development for ranking")
    dataset = read("panel.json")
    rows = [v for v in dataset if v["split"] == args.split]
    ref = read("reference.json")
    if args.verify_only:
        hold = [v for v in dataset if v["split"] == "holdout"]
        result = decision.decide(
            read("holdout.json"),
            scored(hold, ref),
            {v["kepid"] for v in hold if v["prior"]},
        )
        if result != read("verdict.json"):
            raise ValueError("Holdout verdict mismatch")
        print(json.dumps(result, indent=2))
        return
    totals = defaultdict(Counter)
    args.cache.mkdir(exist_ok=True, parents=True)
    todo = [row for row in rows[: args.limit] if "excluded" not in row]
    # Separate processes keep the two CPU scoring contexts isolated.
    with ProcessPoolExecutor(args.workers) as pool:
        results = dict(
            zip(
                (r["kepid"] for r in todo),
                pool.map(
                    replay,
                    todo,
                    repeat(args.cache),
                    repeat(args.offline),
                    repeat(args.rank),
                ),
                strict=True,
            )
        )
    for row in todo:
        for name, case in results[row["kepid"]].items():
            expected = ref[row["kepid"]][name]
            if case["passes"] != expected["passes"] or case["fits"] != expected["fits"]:
                raise ValueError(
                    "Reproduction failed on " + row["kepid"] + " / " + name
                )
            v = totals[name]
            v["n"] += 1
            v["original"] += case["passes"][0]
            v["wider"] += case["passes"][1]
            if args.rank:
                v["challenger"] += case["challenger"]
    if args.rank and args.limit is None:
        stats = period_rank.summarize(rows, ref, results)
        if (ROOT / "ranking.json").exists() and stats != read("ranking.json"):
            raise ValueError("Ranking mismatch")
        print(json.dumps(stats, indent=2))
    elif args.split == "holdout" and args.limit is None:
        result = decision.decide(
            read("holdout.json"),
            scored(rows, results),
            {r["kepid"] for r in rows if r["prior"]},
        )
        if result != read("verdict.json"):
            raise ValueError("Holdout verdict mismatch")
        print(json.dumps(result, indent=2))
    else:
        print(json.dumps(totals, indent=2))


if __name__ == "__main__":
    main()
