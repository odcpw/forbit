"""Compare support, paired interventions and fixed-clock decisions after reveal."""

import io
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "round-three/diagnostic")]
import adaptive as ad
import paired as prior
import standalone

ARMS = ("baseline", "separated", *ad.ARMS)
SCENES = ("natural", "gap")
TOL = 1e-10


def audit(job):
    f, seed, checks, field = job
    t, y = prior.pop.extract(f)
    obs = dict(prior.pop.scenes(seed, t, y))
    runs = {}
    for key, data in obs.items():
        buf = io.BytesIO()
        np.savez(buf, **data)
        digest, sealed = checks[key]
        prior.check(sha256(buf.getvalue()).hexdigest() == digest, "source mismatch")
        old, votes, rows = ad.evaluate(**data)
        prior.check(
            standalone.votes(**data) == {k: votes[k] for k in ("separated", "guarded")},
            "independent vote mismatch",
        )
        prior.check(old == sealed, "decision mismatch")
        runs[key] = (dict(baseline=old["baseline"], **votes), rows)
    scenes = {}
    for scene in SCENES:
        a, b = scene + "_single", scene + "_pair"
        single, first = runs[a]
        pair, both = runs[b]
        data = obs[a]
        prior.check(
            all(np.array_equal(data[k], obs[b][k]) for k in ("t", "first", "second")),
            "unpaired",
        )
        # Interventions after both decisions. Use only the target phase for this audit.
        sky = y[np.searchsorted(t, data["t"])]
        clear = ad.evaluate(**(data | {"y": sky}))[-1]
        effects = {}
        for arm in ad.ARMS:
            prior.check(
                first[arm].keys() == both[arm].keys() == clear[arm].keys(),
                "data-dependent support",
            )
            effects[arm] = {}
            for cycle, (depth, var, limit) in first[arm].items():
                bias = depth - clear[arm][cycle][0]
                signal = both[arm][cycle][0] - depth
                prior.check(abs(bias) <= limit + TOL, "bound violated")
                effects[arm][cycle] = (bias, signal, var, limit)
        scenes[scene] = single, pair, effects
    return field, scenes


def compare(rows, scene):
    cases = [r[scene] for _, r in rows]

    def outcomes(arm):
        c = Counter()
        for single, pair, _ in cases:
            hit = pair[arm] and not single[arm]
            old = pair["baseline"] and not single["baseline"]
            ref = pair["separated"] and not single["separated"]
            c.update(
                {
                    "single": int(single[arm]),
                    "pair": int(pair[arm]),
                    "distinct": int(hit),
                    "original_gate_single": int(single[arm] and single["baseline"]),
                    "original_gate_pair": int(pair[arm] and pair["baseline"]),
                    "gain_vs_original": int(hit and not old),
                    "loss_vs_original": int(old and not hit),
                    "gain_vs_separated": int(hit and not ref),
                    "loss_vs_separated": int(ref and not hit),
                }
            )
        return c

    def effects(arm):
        counts = Counter()
        peak, largest_gain = 0.0, 0.0
        for _, _, data in cases:
            x = data[arm]
            guard = data["guarded"]
            extra = x.keys() - guard.keys()
            shared = x.keys() & guard.keys()
            bias = [abs(v[0]) for v in x.values()]
            affected = sum(v > TOL for v in bias)
            above = sum(v > ad.BUDGET + TOL for v in bias)
            changed = sum(abs(x[k][1] - guard[k][1]) > TOL for k in shared)
            peak = max([peak, *bias])
            counts.update(
                {
                    "events": len(x),
                    "affected": affected,
                    "affected_hosts": int(affected > 0),
                    "above_budget": above,
                    "above_budget_hosts": int(above > 0),
                    "extra_vs_guard": len(extra),
                    "extra_hosts_vs_guard": int(bool(extra)),
                    "lost_vs_guard": len(guard.keys() - x.keys()),
                    "changed_response_on_shared": changed,
                }
            )
            if arm == "adaptive":
                gains = [1 - x[k][2] / v[2] for k, v in data["rescue"].items()]
                largest_gain = max([largest_gain, *gains])
                counts.update(
                    {
                        "lower_variance_than_rescue": sum(g > 1e-10 for g in gains),
                        "extra_vs_rescue": len(x.keys() - data["rescue"].keys()),
                    }
                )
        out = dict(counts, peak_abs_bias_ppm=round(1e6 * peak, 6))
        if arm == "adaptive":
            out["max_variance_saving_vs_rescue_pct"] = round(100 * largest_gain, 6)
        return out

    return {
        "hosts": len(rows),
        "decision": {k: outcomes(k) for k in ARMS},
        "intervention": {k: effects(k) for k in ad.ARMS},
    }


def main():
    m, reveal, d, seal = prior.ledger()
    tasks = list(prior.jobs(m, reveal, d))
    prior.check(len(tasks) * len(prior.pop.KINDS) == len(d), "incomplete host roster")
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(audit, tasks, chunksize=2))
    out = dict(
        status="spent CoRoT development only",
        seal=seal,
        eligible=len(rows),
        inputs=len(d),
        production_eligible=False,
        budget_ppm=1e6 * ad.BUDGET,
        **{s: compare(rows, s) for s in SCENES},
        fields={
            field: {s: compare([r for r in rows if r[0] == field], s) for s in SCENES}
            for field in sorted({f for f, _ in rows})
        },
    )
    prior_result = prior.trial.read(prior.HERE / "summary.json")
    for s in SCENES:
        for arm in ("nominal", "guarded"):
            e = out[s]["intervention"][arm]
            ref = prior_result[s]["effects"][arm + "_after"]
            prior.check(
                e["events"] == ref["events"]
                and e["affected_hosts"] == ref["affected_hosts"]
                and e["peak_abs_bias_ppm"] == ref["max_abs_ppm"],
                "diagnostic drift",
            )
    if sys.argv[1:] == ["--check"]:
        prior.check(out == prior.trial.read(HERE / "summary.json"), "summary differs")
        print("Reproduced all paired decisions, support and leakage measurements.")
    elif len(sys.argv) == 1:
        print(json.dumps(out, indent=2, sort_keys=True, allow_nan=False))
    else:
        raise SystemExit("Usage: python -I replay.py [--check]")


if __name__ == "__main__":
    main()
