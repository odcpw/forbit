"""Read-only population check for a new trial. Keep injection challenges separate."""

import argparse
import json
import math
import sqlite3
from collections import Counter
from contextlib import closing

import survey
from common import DATA, DB, HERE, RAW, fb, sha, utc
from timing_preflight import power

TARGETS = {"CONFIRMED": 300, "FALSE POSITIVE": 300, "EB": 200, "COMPARISON": 200}
CHALLENGE = 48
TRIAL = "short-period-v2"


def power_plan(available):
    # These are design assumptions. Require power after allowed coverage
    # exclusions, even before the additional negative-control vetoes.
    planned = math.ceil(0.9 * TARGETS["CONFIRMED"])
    probability = power(planned, 0.05, 0.01, 0.05)
    shortfall = {group: max(0, n - available[group]) for group, n in TARGETS.items()}
    return dict(
        required=TARGETS,
        available=available,
        missing=shortfall,
        alpha=0.05,
        gain=0.05,
        loss=0.01,
        power=probability,
        minimum_power=0.8,
        at_coverage_floor=planned,
        can_enroll=not any(shortfall.values()) and probability >= 0.8,
    )


def inventory(c):
    c.execute("BEGIN")
    snapshot = json.loads(
        c.execute("select doc from surveys order by rowid desc limit 1").fetchone()[0]
    )
    inputs = {name: snapshot["inputs"][name] for name in ("koi", "eb")}
    for item in inputs.values():
        if sha(RAW / item["sha256"]) != item["sha256"]:
            raise ValueError("Changed catalogue")
    folder = DATA / "panel"
    key = (folder / "manifest").read_text().strip()
    prior = {str(v["kepid"]) for v in fb.read(folder / (key + ".json"))["controls"]}
    pilot = json.loads((HERE / "benchmark/controls.json").read_bytes())
    prior.update(str(v["kepid"]) for v in pilot["controls"])
    # No score filters. Explicitly include zero-trial screens, earlier
    # benchmarks, controls and hosts already assigned to other programs.
    seen = {
        str(k)
        for (k,) in c.execute("""select kic from screens union select kic from controls
         union select kic from trials union select kic from program_runs union select kic from sealed_test
         union select kic from dispatch""")
    }
    stars = {
        str(k)
        for (k,) in c.execute("""select kic from stars where quarters>=12 and mag>0
         and crowd is not null and psf is not null""")
    } - prior
    unlinked = {
        str(k)
        for (k,) in c.execute(
            "select kic from coverage where dr='complete' and links='[]'"
        )
    }
    c.rollback()
    koi = list(survey.rows(inputs, "koi"))
    all_koi = Counter(v["kepid"] for v in koi)
    binaries = {str(int(v["KIC"])): float(v["Per"]) for v in survey.rows(inputs, "eb")}
    labels = {
        v["kepid"]: v["koi_disposition"]
        for v in koi
        if v["kepid"] in stars
        and all_koi[v["kepid"]] == 1
        and v["kepid"] not in binaries
        and 1.2 < float(v["koi_period"] or 0) < 7
    }
    pool = {
        name: {k for k, g in labels.items() if g == name} - seen
        for name in ("CONFIRMED", "FALSE POSITIVE")
    }
    pool["EB"] = {
        k
        for k, p in binaries.items()
        if 1.2 < p < 7 and k not in all_koi and k in stars
    } - seen
    compare = (unlinked & stars) - set(all_koi) - set(binaries) - seen
    # Permanently separate diagnostic stars from the prospective population.
    existing = DATA / "methods" / "challenge.json"
    if existing.exists():
        ids = json.loads(existing.read_bytes())["ids"]
    else:
        ids = sorted(compare, key=lambda k: fb.identity([TRIAL, "injection-only", k]))[
            :CHALLENGE
        ]
    if len(ids) != CHALLENGE or len(set(ids)) != CHALLENGE:
        raise ValueError("Incomplete diagnostic cohort")
    pool["COMPARISON"] = compare - set(ids)
    available = {k: len(v - set(ids)) for k, v in pool.items()}
    return dict(
        trial=TRIAL,
        stamp=utc(),
        manifest=key,
        catalogues=inputs,
        before_exposure=Counter(labels.values())["CONFIRMED"],
        design=power_plan(available),
        ids=ids,
        exposure_now=len(set(ids) & seen),
        population_digest=fb.identity(sorted(seen)),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reserve-diagnostic", action="store_true")
    args = p.parse_args()
    with closing(sqlite3.connect(f"file:{DB}?mode=ro", uri=True)) as c:
        plan = inventory(c)
    if args.reserve_diagnostic:
        folder = DATA / "methods"
        folder.mkdir(exist_ok=True)
        with (folder / "challenge.json").open("x") as f:
            json.dump(plan, f, sort_keys=True)
    print(json.dumps(plan, sort_keys=True))
    if not args.reserve_diagnostic and not plan["design"]["can_enroll"]:
        raise SystemExit("No blind enrollment. Insufficient independent hosts.")


if __name__ == "__main__":
    main()
