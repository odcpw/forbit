"""One-shot transfer trials. Only aggregate outcomes leave the study, once, at closure."""

from collections import Counter
import datetime as dt
import fcntl
import json
import shutil
import time

import numpy as np

import blind_noise as original
from common import HERE, ROOT, archive_sources, fb, sha, utc, write_json
import transfer
from transfer import STORE, GROUPS


def quantify(rows, reference):
    # Keep the original pass criteria, including every individual cell veto.
    comparison = original.compare(
        rows, dict(reference, hosts=transfer.NOISE * len(GROUPS))
    )
    # Additionally target an equal mixture of populations despite coverage losses.
    # Reuse a single host index across BOTH generators, ranges and all 12 test draws.
    rng = np.random.default_rng(906314)
    draws, means, baselines = [], [], []
    for group in GROUPS:
        scores = [x["scores"] for x in rows if x["group"] == group and "scores" in x]
        if not scores:
            continue
        a = np.asarray(scores).reshape(len(scores), original.PILOT + original.TEST, 4)
        differences = []
        old = []
        for j, model in enumerate(reference["models"][group]):
            b = a[:, :, j]
            pilot = b[:, : original.PILOT].max(axis=1)
            p = np.take(model["rates"], np.searchsorted(model["cuts"], pilot))
            y = (b[:, original.PILOT :] > model["checkpoint"]).astype(float)
            loss = (y - model["baseline"]) ** 2
            old.append(loss.mean())
            differences.append(((y - p[:, None]) ** 2 - loss).mean(axis=1))
        d = np.mean(differences, axis=0)
        baselines.append(np.mean(old))
        means.append(d.mean())
        draws.append(rng.choice(d, (10000, len(d))).mean(axis=1))
    interval = (
        np.quantile(np.mean(draws, axis=0), [0.025, 0.975]).tolist()
        if len(draws) == len(GROUPS)
        else None
    )
    eligible = bool(comparison.pop("eligible") and interval and interval[1] < 0)
    return dict(
        **comparison,
        balanced_interval=interval,
        balanced_delta=float(np.mean(means)) if interval else None,
        balanced_baseline=float(np.mean(baselines)) if interval else None,
        passed=eligible,
        scope="Stage 1 p99 transfer only. No rare-tail or post-vetting inference.",
    )


def measure_noise(row, raw):
    import nullsearch as old

    k = row["kic"]
    sweep = old.nullgrid.Sweep(old.screen.unpack(k, raw)[0])
    scores = []
    for i in range(original.PILOT + original.TEST):
        scores.append(sweep.run(old.seeds(k, i)).tolist())
        time.sleep(0.04)
    return dict(scores=scores)


def run(study, rules, sources, measure, summarize):
    import nullsearch as old

    out = STORE / study
    out.mkdir(exist_ok=True)
    lock = (out / "lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    target = transfer.roster()
    manifest = target["plan"]
    files = archive_sources(
        [HERE / f for f in ("balanced.py", "transfer.py", "blind_noise.py", *sources)]
    )
    reference = transfer.reference()
    if (
        manifest["selector"] != files["transfer.py"]
        or manifest["reference"] != transfer.REFERENCE
        or files["blind_noise.py"] != reference["trial"]["blind_noise.py"]
        or fb.identity(old.version()) != fb.identity(reference["source"])
    ):
        raise ValueError("Transfer reference, selector or science source changed")
    rows = [x for x in manifest["rows"] if x["study"] == study]
    n = transfer.NOISE if study == "noise" else transfer.PULSES
    if Counter(x["group"] for x in rows) != Counter({g: n for g in GROUPS}):
        raise ValueError("Unbalanced study")
    deadline = dt.datetime.fromisoformat(manifest["stamp"]).timestamp() + 86400
    plan = dict(
        roster=target["seal"],
        reference=transfer.REFERENCE,
        rules=rules,
        files=files,
        study=study,
        deadline=deadline,
        goal=len(rows),
    )
    seal = fb.identity(plan)
    if not (out / "plan.json").exists():
        write_json(out / "plan.json", dict(plan=plan, stamp=utc(), seal=seal))
    prior = json.loads((out / "plan.json").read_bytes())
    if prior["seal"] != seal or fb.identity(prior["plan"]) != seal:
        raise ValueError("New protocol requires untouched data")
    status = out / "status.json"
    if status.exists() and json.loads(status.read_bytes())["state"] in (
        "Complete",
        "Incomplete",
    ):
        return
    done = {}

    def report(state, **details):
        write_json(
            status,
            dict(
                stamp=utc(),
                state=state,
                seal=seal,
                roster=target["seal"],
                completed=len(done),
                goal=len(rows),
                promoted=False,
                groups=dict(
                    Counter(r["group"] for r in done.values() if "skip" not in r)
                ),
                **details,
            ),
        )

    def load(row):
        k = row["kic"]
        details = json.loads((STORE / (k + ".json")).read_bytes())
        digest = details["digest"]
        link = out / (k + ".result")
        if not link.exists():
            report("Blind scoring")
            path = STORE / (digest + ".fits")
            if sha(path) != digest:
                raise ValueError("Input digest mismatch")
            try:
                result = measure(row, path.read_bytes())
            except old.nullgrid.InsufficientCoverage as exc:
                result = dict(skip=str(exc))
            doc = dict(kic=k, group=row["group"], digest=digest, seal=seal, **result)
            key = fb.identity(doc)
            write_json(out / (key + ".json"), doc)
            write_json(link, key)
        value = fb.read(out / (json.loads(link.read_bytes()) + ".json"))
        if (value["seal"], value["kic"], value["digest"], value["group"]) != (
            seal,
            k,
            digest,
            row["group"],
        ):
            raise ValueError("Changed result binding")
        return value

    while len(done) < len(rows):
        remaining = [
            x
            for x in rows
            if x["kic"] not in done and (STORE / (x["kic"] + ".json")).exists()
        ]
        if not remaining:
            if time.time() >= deadline:
                report("Incomplete", passed=False)
                return
            report("Collecting inputs")
            time.sleep(8)
        for row in remaining:
            while shutil.disk_usage(ROOT).free < 140 * 2**30 or not old.cool():
                report("Thermal or storage pause")
                time.sleep(60)
            done[row["kic"]] = load(row)
    if transfer.roster()["seal"] != target["seal"]:
        raise ValueError("Roster changed")
    results = [done[x["kic"]] for x in rows]
    report("Complete", results=fb.identity(results), **summarize(results, reference))


if __name__ == "__main__":
    run(
        "noise",
        dict(
            endpoint="Host-paired Brier loss at historical p99, 4 pilot and 12 test replicates",
            gate=transfer.reference()["gate"]
            + " and upper equal-stratum bootstrap bound < 0",
        ),
        [],
        measure_noise,
        quantify,
    )
