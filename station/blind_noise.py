"""Prospective paired forecast trial for first-stage maxima. No discovery writes."""

import fcntl
import json
from pathlib import Path
import shutil
import sqlite3
import time

import numpy as np

from common import (
    DATA,
    DB,
    ROOT,
    archive_sources,
    atomic_write,
    fb,
    sha,
    utc,
    write_json,
)

TRIAL = DATA / "blind-noise-v1"
PILOT, TEST, N = 4, 12, 180
GROUPS = ("deep", "long", "outside2", "red")


def forecast(train, checkpoint, baseline):
    """Estimate conditional exceedance rates using only the historical training set."""
    pilot = train[:, :PILOT].max(axis=1)
    cuts = np.quantile(pilot, [0.5, 0.8, 0.95, 0.99])
    classes = np.searchsorted(cuts, pilot)
    outcomes = (train[:, PILOT:] > checkpoint).mean(axis=1)
    # Shrink very rare strata by four host equivalents towards the old forecast.
    rates = [
        (outcomes[classes == i].sum() + 4 * baseline) / ((classes == i).sum() + 4)
        for i in range(len(cuts) + 1)
    ]
    return dict(
        cuts=cuts.tolist(),
        rates=list(map(float, rates)),
        checkpoint=checkpoint,
        baseline=baseline,
    )


def protocol():
    import nullsearch as old

    source = old.version()
    key = fb.identity(source)
    status = json.loads((old.STORE / "status.json").read_text())
    if key != status["version"] or status["hosts"] + status["skipped"] != old.HOSTS:
        raise ValueError("Need a complete matching reference run")
    db = sqlite3.connect(f"file:{old.STORE}/{key}.sqlite?mode=ro", uri=True)
    models = {}
    training = []
    for group in GROUPS:
        values = []
        for k, digest in db.execute(
            """select kic,digest from runs where cohort=? and held=0
            and digest is not null order by kic""",
            (group,),
        ):
            doc = fb.read(old.STORE / (digest + ".json"))
            if fb.identity(doc) != digest or doc["held"] or doc["result"]["kic"] != k:
                raise ValueError("Reference provenance mismatch")
            training.append(digest)
            values.append(doc["result"]["maxima"])
        data = np.asarray(values)
        models[group] = []
        for j, family in enumerate(old.nullgrid.FAMILIES):
            for col, limits in enumerate(old.nullgrid.RANGES):
                (base,) = [
                    m
                    for m in status["model_checks"]
                    if m["cohort"] == group
                    and m["family"] == family
                    and m["period_days"] == list(limits)
                ]
                models[group].append(
                    dict(
                        family=family,
                        period=list(limits),
                        **forecast(
                            data[:, :, j, col], base["checkpoint"], base["prediction"]
                        ),
                    )
                )
    return dict(
        source=source,
        trial=archive_sources([Path(__file__)]),
        models=models,
        training=training,
        excluded=sorted(k for (k,) in db.execute("select kic from runs")),
        hosts=N,
        pilot=PILOT,
        test=TEST,
        endpoint="Paired host mean Brier loss at historical p99",
        gate="Upper paired 95% bound below zero, >=40 usable per cohort, no cell worse, >=5 distinct exceeders per cell and calibration within host interval",
    )


def compare(rows, plan):
    diffs, cells = [], []
    rng = np.random.default_rng(489615)
    passed = True
    for group, models in plan["models"].items():
        values = [x["scores"] for x in rows if x["group"] == group and "scores" in x]
        passed &= len(values) >= 40
        if not values:
            continue
        scores = np.asarray(values).reshape(len(values), PILOT + TEST, 4)
        losses = []
        for i, model in enumerate(models):
            a = scores[:, :, i]
            p = np.take(
                model["rates"], np.searchsorted(model["cuts"], a[:, :PILOT].max(axis=1))
            )
            y = (a[:, PILOT:] > model["checkpoint"]).astype(float)
            diff = ((y - p[:, None]) ** 2 - (y - model["baseline"]) ** 2).mean(axis=1)
            losses.append(diff)
            residual = y.mean(axis=1) - p
            interval = np.quantile(
                rng.choice(residual, (4000, len(values))).mean(axis=1), [0.025, 0.975]
            )
            hits = int((y.sum(axis=1) > 0).sum())
            passed &= bool(
                hits >= 5 and diff.mean() <= 0 and interval[0] <= 0 <= interval[1]
            )
            cells.append(
                dict(
                    group=group,
                    family=model["family"],
                    period=model["period"],
                    hosts=len(values),
                    exceeders=hits,
                    predicted=float(p.mean()),
                    old=model["baseline"],
                    observed=float(y.mean()),
                    bias_interval=interval.tolist(),
                    delta=float(diff.mean()),
                )
            )
        diffs.extend(np.mean(losses, axis=0))
    ci = (
        np.quantile(rng.choice(diffs, (10000, len(diffs))).mean(axis=1), [0.025, 0.975])
        if diffs
        else None
    )
    return dict(
        usable=len(diffs),
        skipped=len(rows) - len(diffs),
        cells=cells,
        delta=float(np.mean(diffs)) if diffs else None,
        interval=ci.tolist() if diffs else None,
        eligible=bool(
            len(rows) == plan["hosts"] and passed and ci is not None and ci[1] < 0
        ),
    )


def main():
    import nullsearch as old

    TRIAL.mkdir(exist_ok=True)
    lock = (TRIAL / "lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    plan = protocol()
    path = TRIAL / "plan.json"
    if not path.exists():
        write_json(path, dict(start=time.time(), plan=plan))
    frozen = json.loads(path.read_text())
    if fb.identity(plan) != fb.identity(frozen["plan"]):
        raise ValueError("Sealed plan differs. Do not reuse this cohort.")
    seal = fb.identity(frozen)
    c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=10)
    roster = TRIAL / "roster.json"
    people = json.loads(roster.read_text()) if roster.exists() else {}
    excluded = set(plan["excluded"])

    def report(stage, done, **details):
        write_json(
            TRIAL / "status.json",
            dict(
                stamp=utc(),
                state=stage,
                seal=seal,
                enrolled=len(people),
                goal=N,
                completed=done,
                promoted=False,
                **details,
            ),
        )

    # Pin only arrivals after protocol lock, before seeing any search or trial scores.
    while len(people) < N:
        if shutil.disk_usage(ROOT).free < 140 * 2**30:
            report("Storage pause", 0)
            time.sleep(60)
            continue
        for item in old.reserve.inventory():
            k = item.kic
            if item.arrived <= frozen["start"] or k in people or k in excluded:
                continue
            row = c.execute(
                """select bucket from dispatch join stars using(kic)
              where kic=? and planets='[]' and not exists(select 1 from screens where kic=?)
              and not exists(select 1 from trials where kic=?)
              and not exists(select 1 from sealed_test where kic=?)""",
                (k,) * 4,
            ).fetchone()
            if not row or row[0] not in GROUPS:
                continue
            try:
                raw = item.read()
            except FileNotFoundError:
                continue
            atomic_write(TRIAL / (item.digest + ".fits"), raw)
            people[k] = dict(group=row[0], digest=item.digest, arrival=item.arrived)
            write_json(roster, people)
            if len(people) == N:
                break
        report("Enrolling fresh arrivals", 0)
        if len(people) < N:
            time.sleep(2)
    commitment = fb.identity([seal, people])
    db = sqlite3.connect(TRIAL / "scores.sqlite")
    db.execute(
        "create table if not exists results(kic text primary key, commitment text, doc text)"
    )
    done = {
        k
        for k, b in db.execute("select kic,commitment from results")
        if b == commitment
    }
    report("Blind scoring", len(done), roster=commitment)
    for k, entry in sorted(people.items()):
        if k in done:
            continue
        while not old.cool() or shutil.disk_usage(ROOT).free < 140 * 2**30:
            report("Thermal or storage pause", len(done), roster=commitment)
            time.sleep(60)
        path = TRIAL / (entry["digest"] + ".fits")
        if sha(path) != entry["digest"]:
            raise ValueError("Changed trial input")
        result = dict(kic=k, **entry)
        try:
            sweep = old.nullgrid.Sweep(old.screen.unpack(k, path.read_bytes())[0])
            scores = []
            for i in range(PILOT + TEST):
                scores.append(sweep.run(old.seeds(k, i)).tolist())
                time.sleep(0.04)
            result["scores"] = scores
        except old.nullgrid.InsufficientCoverage as exc:
            result["skip"] = str(exc)
        with db:
            db.execute(
                "insert into results values(?,?,?)",
                (k, commitment, json.dumps(result, allow_nan=False)),
            )
        done.add(k)
        report("Blind scoring", len(done), roster=commitment)
    rows = [
        json.loads(x)
        for (x,) in db.execute(
            "select doc from results where commitment=? order by kic", (commitment,)
        )
    ]
    if len(rows) != N or fb.identity(json.loads(roster.read_text())) != fb.identity(
        people
    ):
        raise ValueError("Roster changed")
    report(
        "Complete",
        len(rows),
        roster=commitment,
        results=fb.identity(rows),
        **compare(rows, plan),
    )


if __name__ == "__main__":
    main()
