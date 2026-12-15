"""Run design and admission checks for the current research queue. No labels."""

from copy import deepcopy
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT / "blind"), str(ROOT)]
import enroll
from power import design, preflight


def read(path):
    return json.loads(path.read_bytes())


def admission():
    answers = {}
    for name in ("physical", "motion", "blind"):
        plan = read(ROOT / name / "plan.json")
        spent = set()
        # There is no new externally adjudicated physical roster or independent
        # image block list in this release. No counts from simulation qualify.
        fresh = {key: [] for key in plan["samples"]}
        if name == "blind":
            spent = enroll.SPENT
            path = ROOT / "blind/sources.json"
            if path.exists():
                fresh["hosts"] = [
                    enroll.rid(r["file"])
                    for r in read(path)
                    if r["status"] == "eligible"
                ]
        answers[name] = dict(required=plan["samples"], **preflight(plan, fresh, spent))

        counts = answers[name]["observed"]
        if all(counts.values()) and counts != plan["samples"]:
            # Report the cost of attrition without changing the fixed roster.
            observed_plan = dict(plan, samples=counts)
            answers[name]["power_at_observed_counts"] = design(observed_plan)

    # Demonstrate the previous stress failure on published support counts.
    baseline = read(enroll.PREV.parent / "diagnostic/summary.json")["gap"]["stages"][
        "baseline"
    ]
    answers["spent_stress_replay"] = {}
    for group, required in (("single", 20), ("pair", 30)):
        possible = baseline[group + "_eligible_with_anchor"]
        answers["spent_stress_replay"][group] = dict(
            possible=possible, required=required, feasible=possible >= required
        )

    # These alternatives never replace a registered plan.
    answers["sensitivity"] = {}
    for gain, false_alarm in ((0.045, 0.002), (0.06, 0.005)):
        p = deepcopy(enroll.PLAN)
        p["tests"]["paired_recovery"]["gain"] = gain
        p["tests"]["guarded_single"]["alternative"] = false_alarm
        answers["sensitivity"][f"gains {gain}, singles {false_alarm}"] = design(p)[
            "joint_power_floor"
        ]
    p = read(ROOT / "motion/plan.json")
    p["samples"] = dict(faint=768, controls=768)
    answers["sensitivity"]["motion 768 per group"] = design(p)["joint_power_floor"]
    return answers


if __name__ == "__main__":
    print(json.dumps(admission(), allow_nan=False, indent=2))
