"""Public recount of the frozen historical census and paired box interventions."""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from retain import UNTIL, VERSION


def verify(ok):
    if not ok:
        raise ValueError("inconsistent historical records")


def cadence(values):
    early, late = values
    if None in values:
        return "unmeasured"
    if early >= 6:
        return "repeat" if late >= 3 else "early_only"
    return "late_only" if late >= 3 else "neither"


def run():
    ledger = json.loads((HERE / "history.json").read_bytes())
    boxes = json.loads((HERE / "boxes.json").read_bytes())
    reference = json.loads(
        (HERE.parents[2] / "round-three/controls/summary.json").read_bytes()
    )
    versions = defaultdict(Counter)
    strata = defaultdict(Counter)
    geometry = defaultdict(Counter)
    modes = defaultdict(Counter)
    verify(ledger["through"] == UNTIL)
    for n, version, period, *detail in ledger["rows"]:
        verify(n > 0)
        c = versions[version]
        c["enrolled"] += n
        if period == "skipped":
            verify(not detail)
            c["skipped"] += n
            continue
        geom, passed, branch, status, fit, state = detail
        verified = version == VERSION
        matched = status == "Needs review" and fit == "matched"
        verify(status == "-" or passed)
        verify((state != "-") == (verified and status == "Needs review"))
        label = "vetted" if verified else "legacy"
        for out in (
            c,
            strata[label + "_" + period],
            modes[label + "_" + period + "_" + geom],
        ):
            out["eligible"] += n
            if passed:
                out["screen"] += n
                if branch != "none":
                    out["passed_with_matching_path"] += n
                    out["matching_" + branch] += n
                    if status == "-":
                        out["matching_path_no_cpu"] += n
            if status != "-":
                out["cpu"] += n
            if status == "Needs review":
                out["review"] += n
            if matched:
                out["matched_review"] += n
                out["matched_" + ("unmeasured" if state == "-" else state)] += n
        if verified and matched:
            geometry["binary_" + state][geom] += n
    verify(sum(v["enrolled"] for v in versions.values()) == 10041)
    for key, v in geometry.items():
        verify(reference["geometry"][key] == v)
    totals = Counter()
    outcomes = defaultdict(Counter)
    for geom, phase, counts, full, background in boxes["outcomes"]:
        verify(geom in ("partial", "full") and phase in ("near", "far"))
        totals[geom] += 1
        totals[phase] += 1
        totals["with_secondary_samples_in_both"] += int(min(counts[:2]) > 0)
        totals["after_mask_in_both"] += int(min(counts[2:]) > 0)
        totals["all_masked_cadences"] += sum(counts[:2]) if max(counts[2:]) == 0 else 0
        verify(cadence(full[0]) not in ("repeat", "unmeasured"))
        repeats = []
        for key, s, b in zip(
            ("original", "ephemeris", "ephemeris_width"), full, background, strict=True
        ):
            results = outcomes[key]
            results[cadence(s)] += 1
            results["primary_only_" + cadence(b)] += 1
            if cadence(s) == "repeat":
                repeats.append(key)
                results["repeat_" + phase] += 1
                results["repeat_" + geom] += 1
        totals["both_retimed_gates"] += int(len(repeats) == 2)
        totals["either_retimed_gate"] += int(bool(repeats))
    for geom in ("partial", "full"):
        verify(totals[geom] == geometry["binary_clear"][geom])
    return {
        "versions": versions,
        "pooled_counts": strata,
        "by_geometry": modes,
        "cases": totals,
        "gates": outcomes,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
