"""After the reveal, isolate the primary's effect on secondary event depth.

Regenerate observations in memory from the pinned telescope files. No downloads,
hidden working directory, case files or changes to the original trial.
"""

import io
import json
import random
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
TRIAL = HERE.parent / "blind"
sys.dont_write_bytecode = True
sys.path.insert(0, str(TRIAL))
import challenge as trial
import estimator as method
import population as pop
import recurrence as ref

RESULT = TRIAL / "result"
SCENES = ("natural", "gap")
ARMS = ("baseline", "nominal", "guarded")
D = method.D
EPS_PPM = 1e-4
FINAL_SEAL = "240fb260de3c20f5ed00c359d6ea76e7944915a8fa4549bd6851c3c1efd5714b"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def ledger():
    previous = None
    for i in range(4):
        seal = RESULT / f"seal-{i}.json"
        rec = trial.read(seal)
        check(rec["previous"] == previous, "Broken seal chain")
        for f, digest in rec["files"].items():
            check(trial.digest(RESULT / f) == digest, f)
        previous = trial.digest(seal)
    check(previous == FINAL_SEAL, "Not the frozen CoRoT 01 trial")
    check(
        trial.versions() == trial.read(RESULT / "spec.json"),
        "Source or environment differs",
    )
    m = trial.read(RESULT / "manifest.json")
    check(trial.digest(RESULT / "reveal.json") == m["labels"], "Reveal differs")
    r, d = (trial.read(RESULT / (x + ".json")) for x in ("reveal", "decisions"))
    check(
        trial.reduce(m, d, r["truth"]) == trial.read(RESULT / "summary.json"),
        "Summary differs",
    )
    return m, r, d, previous


def jobs(m, reveal, decisions):
    rows = trial.read(TRIAL / "sources.json")
    selected = trial.read(TRIAL / "selection.json")["roster"]
    check(selected == [[s["field"], s["file"]] for s in rows], "Source order changed")
    rng = random.Random(reveal["seed"])
    sky = []
    for i, (source, ent) in enumerate(zip(rows, m["roster"], strict=True)):
        check(
            ent["index"] == i and ent["field"] == source["field"],
            "Source identity mismatch",
        )
        f = trial.CACHE / source["file"]
        check(trial.digest(f) == source["sha256"], "Telescope file differs")
        head = fits.getheader(f)
        ra, dec = np.radians([float(head["ALPHA"]), float(head["DELTA"])])
        vec = np.array(
            [np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)]
        )
        check(np.isfinite(vec).all(), "Non-finite coordinates")
        if any(np.linalg.norm(v - vec) <= 2 * np.sin(np.deg2rad(0.025)) for v in sky):
            check(ent.get("excluded") == "neighbour", "Neighbour mismatch")
            continue
        check("excluded" not in ent, "Unexpected exclusion")
        sky.append(vec)
        seed = rng.getrandbits(128)
        checks = {}
        for kind in pop.KINDS:
            tag = f"{rng.getrandbits(128):032x}"
            check(reveal["truth"][tag] == [i, kind], "Regenerated labels differ")
            checks[kind] = m["inputs"][tag], decisions[tag]
        yield f, seed, checks, source["field"]


def events(t, y, second):
    z = method.curve(t, y)
    return ref.events(z, *second, ref.noise(z))


def measure(t, original, one, two, first, second, records):
    """Keep time, noise background and masks identical within each difference."""
    p, h, w = first
    q, e, v = second
    midpoint = ((t[0] + t[-1]) / 2 - e) / q
    distance = np.abs(method.phase(t, p, h))
    out = {}
    for name, padding in zip(ARMS, (None, 0, D), strict=True):
        keep = (
            np.ones(len(t), bool)
            if padding is None
            else distance > (w + D) / 2 + padding
        )
        sky, primary, pair = (
            events(t[keep], y[keep], second) for y in (original, one, two)
        )
        check(
            np.array_equal(sky.cycle, primary.cycle)
            and np.array_equal(sky.cycle, pair.cycle),
            "Flux-dependent cycle selection",
        )
        if padding is None:
            separated = (
                np.abs(method.phase(e + q * primary.cycle, p, h)) > (w + v) / 2 + D
            )
            cycles = primary.cycle[separated]
        take = np.isin(primary.cycle, cycles)
        ids = primary.cycle[take]
        for d in records:
            expected = d["separated_events"] if padding is None else d[name]["events"]
            check(len(ids) == expected, "Event count disagrees with sealed record")
        diff = (primary.depth[take] - sky.depth[take]) * 1e6
        plant = (pair.depth[take] - primary.depth[take]) * 1e6
        both = len(ids) >= 3 and np.any(ids <= midpoint) and np.any(ids > midpoint)
        c = Counter(
            hosts=1,
            events=len(ids),
            any_event=int(len(ids) > 0),
            three_events=int(len(ids) >= 3),
            three_spanning_halves=int(both),
        )
        for role, d in zip(("single", "pair"), records, strict=True):
            c[role + "_anchor"] = int(d["anchor"])
            c[role + "_eligible_with_anchor"] = int(both and d["anchor"])
            if padding is None:
                score, accepted = d["raw_depth_score"], d["baseline"]
            else:
                score, accepted = d[name]["score"], d[name]["passed"]
            c[role + "_score_ge_5"] = int(score is not None and score >= 5)
            c[role + "_score_ge_5_with_anchor_and_both_halves"] = int(
                both and d["anchor"] and score is not None and score >= 5
            )
            c[role + "_accepted"] = int(accepted)
        out[name] = (
            c,
            dict(zip(ids, diff, strict=True)),
            dict(zip(ids, plant, strict=True)),
        )
    return out


def audit(job):
    f, seed, checks, field = job
    t, y = pop.extract(f)
    scenes = {}
    for kind, obs in pop.scenes(seed, t, y):
        buf = io.BytesIO()
        np.savez(buf, **obs)
        digest, decision = checks[kind]
        check(sha256(buf.getvalue()).hexdigest() == digest, "Input regeneration failed")
        check(method.measure(**obs) == decision, "Decision replay failed")
        scenes[kind] = obs
    tested = {}
    for name in SCENES:
        kinds = (name + "_single", name + "_pair")
        a, b = (scenes[k] for k in kinds)
        check(
            all(np.array_equal(a[k], b[k]) for k in ("t", "first", "second")),
            "Unpaired controls",
        )
        idx = np.searchsorted(t, a["t"])
        check(np.array_equal(t[idx], a["t"]), "Telescope timestamp mismatch")
        tested[name] = measure(
            a["t"],
            y[idx],
            a["y"],
            b["y"],
            a["first"],
            a["second"],
            [checks[k][1] for k in kinds],
        )
    return field, tested


def describe(groups):
    """Effects are in ppm. Each input list represents one host."""
    used = [x for x in groups if x]
    a = np.array([item for x in used for item in x])
    if not len(a):
        return {"hosts": 0, "events": 0}
    return {
        "hosts": len(used),
        "events": len(a),
        "positive": int(sum(a > EPS_PPM)),
        "negative": int(sum(a < -EPS_PPM)),
        "affected_hosts": sum(any(abs(x) > EPS_PPM for x in values) for values in used),
        "mean_abs_ppm": round(float(np.mean(np.abs(a))), 6),
        "mean_ppm": round(float(np.mean(a)), 6),
        "median_ppm": round(float(np.median(a)), 6),
        "max_abs_ppm": round(float(max(abs(a))), 6),
        "mean_equal_host_ppm": round(float(np.mean([np.mean(x) for x in used])), 6),
    }


def summarize(all_rows, scene):
    stages = defaultdict(Counter)
    fields = defaultdict(lambda: defaultdict(Counter))
    groups = defaultdict(list)
    for field, row in all_rows:
        arms = row[scene]
        _, base, signal = arms["baseline"]
        groups["original_bias"].append(list(base.values()))
        nominal, guarded = arms["nominal"][1], arms["guarded"][1]
        common = sorted(nominal.keys() & guarded.keys())
        groups["common_nominal"].append([nominal[j] for j in common])
        groups["common_guarded"].append([guarded[j] for j in common])
        groups["nominal_only"].append([nominal[j] for j in nominal if j not in guarded])
        groups["guarded_only"].append([guarded[j] for j in guarded if j not in nominal])
        for arm, (counts, bias, plant) in arms.items():
            stages[arm].update(counts)
            fields[field][arm].update(counts)
            if arm == "baseline":
                continue
            # Pair by the original cycle ID rather than by event order after clipping.
            groups[arm + "_before"].append([base[j] for j in bias])
            groups[arm + "_after"].append(list(bias.values()))
            groups[arm + "_lost_before"].append(
                [base[j] for j in base if j not in bias]
            )
            groups[arm + "_pair_increment_before"].append([signal[j] for j in bias])
            groups[arm + "_pair_increment_after"].append(list(plant.values()))
            groups[arm + "_pair_increment_change"].append(
                [plant[j] - signal[j] for j in bias]
            )
    return {
        "stages": stages,
        "fields": fields,
        "effects": {k: describe(v) for k, v in groups.items()},
    }


def main():
    m, reveal, d, seal = ledger()
    tasks = list(jobs(m, reveal, d))
    check(len(tasks) * len(pop.KINDS) == len(d), "Incomplete host set")
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(audit, tasks, chunksize=3))
    result = dict(
        status="post-reveal descriptive only",
        source_seal=seal,
        input_files=len(m["inputs"]),
        eligible=len(rows),
        near_zero_ppm=EPS_PPM,
        **{scene: summarize(rows, scene) for scene in SCENES},
    )
    if sys.argv[1:] == ["--check"]:
        check(result == trial.read(HERE / "summary.json"), "Paired summary differs")
        print(
            "Reproduced all input hashes, decisions, event counts and paired depth diagnostics."
        )
    elif len(sys.argv) == 1:
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    else:
        raise SystemExit("Usage: python -I paired.py [--check]")


if __name__ == "__main__":
    main()
