"""Reproducible off-line period-search controls. No writes to discovery tables."""

import fcntl
import hashlib
import shutil
import sqlite3
import subprocess
import sys
import time
import traceback

import gpu
import nullgrid
import numpy as np
import reserve
import screen
from common import (
    DATA,
    DB,
    HERE,
    ROOT,
    archive_sources,
    atomic_write,
    fb,
    sha,
    utc,
    write_json,
)

STORE = DATA / "null-search"
DRAWS = 64
HOSTS = 2400
MAX_CACHE = 13_000_000_000


def version():
    import cupy

    files = archive_sources(
        [
            HERE / f
            for f in (
                "nullsearch.py",
                "nullgrid.py",
                "nullgrid.cu",
                "fold.cu",
                "gpu.py",
                "screen.py",
                "science.py",
                "follow.py",
                "../engine/transit.py",
            )
        ]
    )
    return {
        "files": files,
        "deps": fb.versions(),
        "cupy": cupy.__version__,
        "fnp": sha(next((HERE.parent / "fnp/fnp_python").glob("*.so"))),
        "grid": gpu.GRID_VERSION,
        "draws": DRAWS,
    }


def seeds(k, i):
    return [
        int(fb.identity(["null-v1", k, name, i])[:8], 16) for name in nullgrid.FAMILIES
    ]


def audit(a):
    """Replay both ranges and conditional masking before the catalogue veto."""
    early = a[4] <= screen.transit.PARAMS["last_training_quarter"]
    peaks, _, _ = gpu.survey(a[:, early])
    first = screen.evaluate(a, peaks, polish=True)
    branches = {"primary": first}
    if first["flags"]:
        alt = gpu.conditioned(a, first)
        train = alt[:, alt[4] <= screen.transit.PARAMS["last_training_quarter"]]
        if train.shape[1] >= 800:
            other, _, _ = gpu.survey(train)
            branches["masked"] = screen.evaluate(alt, other, polish=True)
    distant, _, _ = gpu.survey(a[:, early], 60, 300)
    branches["extended"] = screen.extended(a, distant)
    return {
        name: {
            field: row[field]
            for field in ("period", "hours", "epoch", "flags", "training", "holdout")
        }
        for name, row in branches.items()
    }


def run(k, raw, sha256):
    if hashlib.sha256(raw).hexdigest() != sha256:
        raise ValueError("Survey input changed")
    a = screen.unpack(k, raw)[0]
    sweep = nullgrid.Sweep(a)
    scores = np.empty((DRAWS, 2, 2), dtype=np.float32)
    for i in range(DRAWS):
        scores[i] = sweep.run(seeds(k, i))
        time.sleep(0.04)
    audits = []
    for j, family in enumerate(nullgrid.FAMILIES):
        # Index zero is selected before observing the scores, even if a winner.
        for i in sorted({0, *map(int, scores[:, j, :].argmax(axis=0))}):
            sweep.generate(seeds(k, i))
            a = sweep.realization(j)
            audits.append(
                {"family": family, "index": i, "random": i == 0, "branches": audit(a)}
            )
    return {"kic": k, "input": sha256, "maxima": scores.tolist(), "audits": audits}


def tail_model(fit, hold):
    """Fit only within cohort/family/grid. Entire hosts are withheld together."""
    from scipy.stats import genpareto

    train = np.asarray(fit, dtype=float)
    test = np.asarray(hold, dtype=float)
    u, checkpoint = np.quantile(train, [0.95, 0.99])
    peaks = train[train > u] - u
    if len(peaks) < 200 or checkpoint <= u or np.ptp(peaks) == 0:
        return {"state": "Insufficient tail variation"}
    shape, _, scale = genpareto.fit(peaks, floc=0)
    if not np.isfinite([shape, scale]).all() or scale <= 0:
        return {"state": "Unstable fit"}
    prediction = float(
        len(peaks) / train.size * genpareto.sf(checkpoint - u, shape, scale=scale)
    )
    # Resample host rows, never individual draws from a shared light curve.
    observed = np.mean(test > checkpoint, axis=1)
    rng = np.random.default_rng(8945)
    interval = np.quantile(
        rng.choice(observed, (2000, len(observed))).mean(axis=1), [0.025, 0.975]
    )
    if not np.isfinite(prediction):
        return {"state": "Unstable tail"}
    return {
        "state": "Inside interval"
        if interval[0] <= prediction <= interval[1]
        else "Outside interval",
        "threshold": float(u),
        "checkpoint": float(checkpoint),
        "shape": float(shape),
        "scale": float(scale),
        "prediction": prediction,
        "observed": float(observed.mean()),
        "interval": interval.tolist(),
        "training_hosts": len(train),
        "held_out_hosts": len(test),
    }


def models(db):
    eligible = db.execute("""select cohort, count(*)-sum(held),sum(held) from runs
         where digest is not null group by cohort""").fetchall()
    results = []
    for group, fit_n, held_n in eligible:
        if fit_n < 100 or held_n < 40:
            continue
        samples = [[], []]
        for held, digest in db.execute(
            """select held,digest from runs where cohort=?
                  and digest is not null order by kic""",
            (group,),
        ):
            samples[held].append(
                fb.read(STORE / (digest + ".json"))["result"]["maxima"]
            )
        train, test = map(np.asarray, samples)
        for j, name in enumerate(nullgrid.FAMILIES):
            for col, limits in enumerate(nullgrid.RANGES):
                results.append(
                    dict(
                        cohort=group,
                        family=name,
                        period_days=limits,
                        **tail_model(train[:, :, j, col], test[:, :, j, col]),
                    )
                )
    return results


def next_curve(db, survey):
    # Resume a pinned input even after the rolling buffer has moved on.
    row = db.execute(
        """select kic,sha256 from runs where digest is null
        and (error is null or retry<=?) order by rowid limit 1""",
        (time.time(),),
    ).fetchone()
    if row:
        return row
    if db.execute("select count(*) from runs").fetchone()[0] >= HOSTS:
        return
    choices = reserve.inventory()
    # Sample before looking at any screen result. Exclude known-planet subtraction.
    choices.sort(key=lambda x: fb.identity(["order-v1", x.kic]))
    for item in choices:
        k = item.kic
        if db.execute("select 1 from runs where kic=?", (k,)).fetchone():
            continue
        row = survey.execute(
            """select d.bucket, d.version from dispatch d
           join stars s using(kic)
           where s.kic=? and s.planets='[]' and d.bucket!='focus'""",
            (k,),
        ).fetchone()
        if not row:
            continue
        try:
            raw = item.read()
        except FileNotFoundError:
            continue
        path = STORE / (item.digest + ".fits")
        if not path.exists():
            if (
                sum(p.stat().st_size for p in STORE.glob("*.fits")) + len(raw)
                > MAX_CACHE
            ):
                raise OSError("Control input cache full")
            atomic_write(path, raw)
        held = int(fb.identity(["hold-v1", k])[:8], 16) % 4 == 0
        with db:
            db.execute(
                """insert into runs(kic,sha256,cohort,survey,held)
                values(?,?,?,?,?)""",
                (k, item.digest, *row, held),
            )
        return k, item.digest


def status(db, key, start, session, phase, tails, current=None):
    row = db.execute("""select count(digest), count(retry) filter(where error is not null),sum(refits),sum(random_hits),
                         sum(held) filter(where digest is not null),
                         count(error) filter(where retry is null) from runs""").fetchone()
    completed, errors, refits, hits, held, skipped = row
    write_json(
        STORE / "status.json",
        {
            "stamp": utc(),
            "version": key,
            "state": phase,
            "current": current,
            "hosts": completed,
            "controls": completed * DRAWS * 2,
            "refits": refits or 0,
            "held": held or 0,
            "random_audits": completed * 2,
            "random_hits": hits or 0,
            "deferred": errors,
            "skipped": skipped,
            "model_checks": tails,
            "session_controls": session * DRAWS * 2,
            "session_seconds": round(time.monotonic() - start, 2),
        },
    )


def cool():
    out = subprocess.check_output(
        [
            "nvidia-smi",
            "--id=0",
            "--query-gpu=temperature.gpu",
            "--format=csv,noheader,nounits",
        ],
        text=True,
        timeout=10,
    )
    return float(out.strip()) < 80


def main():
    STORE.mkdir(exist_ok=True)
    source = version()
    key = fb.identity(source)
    if len(sys.argv) == 3 and sys.argv[1] == "verify":
        digest = sys.argv[2]
        if len(digest) != 64 or any(x not in "abcdef0123456789" for x in digest):
            raise ValueError("Invalid replay identifier")
        doc = fb.read(STORE / (digest + ".json"))
        if doc["source"] != source:
            raise ValueError("Use the archived version")
        expected = doc["result"]
        h = expected["input"]
        actual = run(expected["kic"], (STORE / (h + ".fits")).read_bytes(), h)
        if fb.identity(actual) != fb.identity(expected):
            raise ValueError("Replay disagreement")
        print("Verified", digest)
        return
    if len(sys.argv) != 1:
        raise SystemExit("Usage: nullsearch.py [verify DIGEST]")
    lock = (STORE / "worker.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    db = sqlite3.connect(STORE / (key + ".sqlite"))
    db.execute("""create table if not exists runs(kic text primary key, sha256 text,
        cohort text, survey text, held integer, digest text, refits integer,
        random_hits integer, error text, retry real)""")
    survey = sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=10)
    session, start = 0, time.monotonic()
    tails = models(db)
    while True:
        if shutil.disk_usage(ROOT).free < 140 * 2**30 or not cool():
            status(db, key, start, session, "Cooling or storage pause", tails)
            time.sleep(60)
            continue
        target = next_curve(db, survey)
        if not target:
            status(db, key, start, session, "Waiting or sample complete", models(db))
            time.sleep(600)
            continue
        k, h = target
        status(db, key, start, session, "Two CUDA streams", tails, k)
        try:
            result = run(k, (STORE / (h + ".fits")).read_bytes(), h)
            hits = sum(
                1
                for a in result["audits"]
                if a["random"] and any(not b["flags"] for b in a["branches"].values())
            )
            cohort, generation, held = db.execute(
                "select cohort,survey,held from runs where kic=?", (k,)
            ).fetchone()
            doc = {
                "result": result,
                "source": source,
                "created": utc(),
                "cohort": cohort,
                "survey": generation,
                "held": bool(held),
            }
            digest = fb.identity(doc)
            write_json(STORE / (digest + ".json"), doc)
            with db:
                db.execute(
                    """update runs set digest=?,refits=?,random_hits=?,error=null
                        where kic=?""",
                    (digest, len(result["audits"]), hits, k),
                )
            print("Swept", k, digest, flush=True)
            session += 1
        except nullgrid.InsufficientCoverage as exc:
            # Re-reading exactly the same pinned curve cannot add coverage.
            with db:
                db.execute(
                    "update runs set error=?,retry=null where kic=?", (str(exc), k)
                )
            continue
        except (
            OSError,
            ValueError,
            ArithmeticError,
            RuntimeError,
            sqlite3.Error,
        ) as exc:
            traceback.print_exc()
            with db:
                db.execute(
                    "update runs set error=?,retry=? where kic=?",
                    (str(exc)[:160], time.time() + 21600, k),
                )
            time.sleep(3)
            continue
        if session % 50 == 0:
            tails = models(db)


if __name__ == "__main__":
    main()
