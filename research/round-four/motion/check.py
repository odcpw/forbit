"""Offline reanalysis of the full-search scores with no astronomy dependencies."""

import argparse
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
METHODS = ("split", "sum", "balanced", "linked")
NULLS = ("blank", "flare", "one_night", "broken")
LEVELS = ("faint", "medium", "bright")


def rows(data, key, groups):
    columns = ["case", "family", "group", "valid", "covered"]
    columns.extend(f"{m}_{k}" for m in METHODS for k in ("score", "arcsec"))
    if data["columns"] != columns:
        raise ValueError("bad columns")
    seen = set()
    for raw in data[key]:
        row = dict(zip(columns, raw, strict=True))
        i = row["case"]
        group = row["group"]
        if not (0 <= i < 120 and group in groups and (group, i) not in seen):
            raise ValueError("bad pairing")
        seen.add((group, i))
        if (
            row["family"] != ("slow" if i % 2 else "fast")
            or not 0 <= row["valid"] <= 1681
        ):
            raise ValueError("bad family or path count")
        for m in METHODS:
            score, error = row[m + "_score"], row[m + "_arcsec"]
            if score is not None and not math.isfinite(score):
                raise ValueError("nonfinite score")
            if (error is not None) != (group in LEVELS and score is not None):
                raise ValueError("missing localization")
            if error is not None and not (0 <= error < math.inf):
                raise ValueError("invalid error")
        yield row
    if len(seen) != 120 * len(groups):
        raise ValueError("missing cases")


def analyze(data, percent=None, *, retrospective_cap=None):
    cal = list(rows(data, "calibration", NULLS))
    evaluation = list(rows(data, "evaluation", NULLS + LEVELS))
    report = {}
    for method in METHODS:
        # Each input contributes one score, including rejected links as -infinity.
        def score(row, field=method + "_score"):
            s = row[field]
            return -math.inf if s is None else s

        if retrospective_cap is None:
            limit = len(cal) * percent // 100
            reference = cal
        else:
            limit = retrospective_cap
            reference = [r for r in evaluation if r["group"] in NULLS]
        threshold = sorted(map(score, reference), reverse=True)[limit]
        if not math.isfinite(threshold):
            raise ValueError("no finite threshold")
        accepted = [r for r in evaluation if score(r) > threshold]
        false = [r for r in accepted if r["group"] in NULLS]
        recovery = {}
        for group in LEVELS:
            positives = [r for r in accepted if r["group"] == group]
            correct = [r for r in positives if r[method + "_arcsec"] <= 3]
            fast = sum(r["family"] == "fast" for r in correct)
            recovery[group] = {
                "recovered": len(correct),
                "wrong": len(positives) - len(correct),
                "fast": fast,
                "slow": len(correct) - fast,
            }
        report[method] = dict(
            threshold=threshold,
            calibration_calls=sum(score(r) > threshold for r in cal),
            false_calls=len(false),
            affected_cases=len({r["case"] for r in false}),
            false_by_group={g: sum(r["group"] == g for r in false) for g in NULLS},
            **recovery,
        )
    pairs = {}
    for method in ("split", "sum", "linked"):

        def ok(row, m):
            score = row[m + "_score"]
            return (
                score is not None
                and score > report[m]["threshold"]
                and row[m + "_arcsec"] <= 3
            )

        faint = [r for r in evaluation if r["group"] == "faint"]
        changes = [int(ok(r, "balanced")) - int(ok(r, method)) for r in faint]
        pairs[method] = {"gained": changes.count(1), "lost": changes.count(-1)}
    return {"methods": report, "balanced_vs_faint": pairs}


def reduce_ledger(data):
    evaluation = list(rows(data, "evaluation", NULLS + LEVELS))
    coverage = {
        f: sum(
            r["covered"]
            for r in evaluation
            if r["family"] == f and r["group"] == "faint"
        )
        for f in ("fast", "slow")
    }
    # Post-hoc sensitivity only. These decisions use the evaluation labels.
    retrospective = {}
    for cap in (0, 1, 2, 4, 8):
        report = analyze(data, retrospective_cap=cap)
        retrospective[str(cap)] = {
            method: {
                "false_calls": r["false_calls"],
                "faint": r["faint"]["recovered"],
                "wrong": r["faint"]["wrong"],
            }
            for method, r in report["methods"].items()
        }
    return {
        "fresh_blocks": 0,
        "promotion": False,
        "fields": 1,
        "nights": 2,
        "calibration_nulls": len(data["calibration"]),
        "evaluation_nulls": 480,
        "evaluation_per_level": 120,
        "covered_per_level": coverage,
        "main_two_percent": analyze(data, 2),
        "sensitivity_one_percent": analyze(data, 1),
        "retrospective_max_false_calls": retrospective,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--print", action="store_true", dest="display")
    output = reduce_ledger(json.loads((ROOT / "ledger.json").read_bytes()))
    if parser.parse_args().display:
        print(json.dumps(output, indent=2, allow_nan=False))
    elif output != json.loads((ROOT / "summary.json").read_bytes()):
        raise SystemExit("changed motion results")
    else:
        print("Recomputed two-night motion thresholds, links and paired recoveries.")
