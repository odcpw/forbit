"""Spare-capacity research. Results stay separate from the catalogue and review gates."""

from contextlib import closing
import hashlib
import json
import subprocess
import time
import traceback
import zlib

import numpy as np
from scipy.stats import binomtest

from common import HERE, archive_sources, fb, utc
import brighten
import gpu
import k2
import nullsearch
import pulse_bank as bank
import pulse_trial as trial
import reservoir as store
import screen

BATCH = 64


def compare_periods(a):
    """Subharmonics predict additional events. Test every covered window before opening late data."""
    clean, modes = bank.residuals(a)
    early = clean[4] <= bank.SPLIT
    train = clean[:, early]
    options = []
    for band in bank.BANDS:
        seed = bank.propose(train, *band)
        if not seed:
            continue
        for divisor in range(1, 9):
            p = seed["period"] / divisor
            if p < 0.7 or seed["width"] / p > 0.09:
                break
            s = bank.events(train, p, seed["epoch"], seed["width"], seed["shape"])
            if bank.supported(s, True):
                options.append(dict(seed, period=p, early=s, divisor=divisor))
    if not options:
        return None
    # One proposal across both bands. Every additional predicted pulse can help or hurt.
    best = max(options, key=lambda x: x["early"]["trimmed"])
    late = bank.events(
        clean[:, ~early], best["period"], best["epoch"], best["width"], best["shape"]
    )
    first = best["early"]
    passed = bank.supported(late, False) and abs(
        first["amplitude"] - late["amplitude"]
    ) <= 4 * np.hypot(first["error"], late["error"])
    return dict(best, later=late, passed=bool(passed), tested=len(options), modes=modes)


def excursions(a):
    """Describe the largest signed multi-cadence excursion with bracketing sidebands."""
    t, y, e, s, q = a
    # A seven-point centre, equal flanks, and unscored gaps either side.
    if len(t) < 29:
        return None

    def contrast(v):
        w = np.convolve(v, np.ones(7) / 7, "valid")
        return w[11:-11] - (w[:-22] + w[22:]) / 2

    dy = contrast(y)
    level = dy / (e[14:-14] * np.sqrt(1.5 / 7))
    good = (t[28:] - t[:-28] < 0.61) & (q[28:] == q[:-28]) & np.isfinite(level)
    if not good.any():
        return None
    j = int(np.argmax(np.where(good, abs(level), -1)))
    i = j + 14
    return dict(
        day=float(t[i]),
        ppm=float(1e6 * dy[j]),
        contrast=float(level[j]),
        aperture_agrees=bool(contrast(s)[j] * dy[j] > 0),
    )


def measure(k, raw, kind, origin):
    if kind == "k2":
        meta, a = k2.unpack(origin, raw)
        if a is None or min(np.sum(a[4] == i) for i in (0, 1)) < 250:
            return dict(**meta, state="coverage")
        # Use a fixed 65/35 split within this campaign and always disclose the shorter baseline.
        early = a[4] == 0
        peaks, _, _ = gpu.survey(a[:, early], 0.7, 10)
        a[4] = np.where(early, 1, 15)
        fit = gpu.refine(a, peaks)
        return dict(
            **meta,
            state="K2 screen",
            period=fit["best"]["period"],
            early=fit["training"],
            later=fit["holdout"],
        )
    arrays = []
    _, ra, dec, _ = screen.unpack(k, raw, lambda h, d: arrays.append(bank.series(d)))
    a = arrays[0]
    pulse = compare_periods(a) if trial.coverage(a) else None
    return dict(
        name="KIC " + k,
        ra=ra,
        dec=dec,
        state="Shadow search",
        pulse=pulse,
        excursion=excursions(a),
    )


def experiment(k, raw, index):
    base = screen.unpack(k, raw)[0]
    if not trial.coverage(base):
        return dict(skip="coverage")
    truth = trial.challenge(
        dict(kic=k, index=trial.NOISE + index),
        float(np.median(base[2, base[4] <= bank.SPLIT])),
    )
    edges = base[0, [0, -1]].tolist()

    def compare(kind):
        arrays = []

        def inject(h, d):
            trial.inject(d, kind, truth)
            arrays.append(bank.series(d))

        a = screen.unpack(k, raw, inject)[0]
        before = []
        if trial.coverage(a):
            a[1] = 2 - a[1]
            for band in bank.BANDS:
                v = brighten.pulse(a, *band)
                if not v["flags"]:
                    before.append(v)
        candidate = compare_periods(arrays[0]) if trial.coverage(arrays[0]) else None
        after = [candidate] if candidate and candidate["passed"] else []
        return dict(baseline=before, candidate=after)

    return dict(
        truth=truth,
        edges=edges,
        cases={kind: compare(kind) for kind in (*trial.CONTROLS, "signal")},
    )


def result(rows):
    # Reuse the locked paired endpoint, without claiming the four former stellar strata.
    wins = losses = extra = base = new = 0
    strata = [[0, 0] for _ in range(4)]
    for j, r in enumerate(rows):
        if "cases" not in r:
            continue
        cases = r["cases"]
        a, b = [
            any(trial.recovered(p, r["truth"], r["edges"]) for p in cases["signal"][m])
            for m in trial.METHODS
        ]
        strata[j % 4][0] += a
        strata[j % 4][1] += b
        wins += b and not a
        losses += a and not b
        base += a
        new += b
        extra += any(
            cases[c]["candidate"] and not cases[c]["baseline"] for c in trial.CONTROLS
        )
    prob = (
        float(binomtest(wins, wins + losses, 0.5, alternative="greater").pvalue)
        if wins + losses
        else 1.0
    )
    return dict(
        baseline=base,
        candidate=new,
        wins=wins,
        losses=losses,
        paired_p=prob,
        extra=extra,
        skipped=sum("cases" not in x for x in rows),
        strata=strata,
        promoted=False,
    )


def raw_bytes(row):
    data = zlib.decompress(row[2])
    if hashlib.sha256(data).hexdigest() != row[1]:
        raise ValueError("Reservoir input mismatch")
    return data


def enroll(index, c, src, start):
    # Selection has no access to scores. The dispatch must postdate the method lock.
    last = c.execute("select coalesce(max(arrival),0) from considered").fetchone()[0]
    arrivals = src.execute(
        "select rowid,k,digest from curves where rowid>? and origin='rolling' and stamp>? order by rowid limit 128",
        (last, start),
    ).fetchall()
    for serial, k, h in arrivals:
        row = index.execute(
            """select a.gaia from dispatch d join stars s using(kic)
            join coverage a using(kic) where d.kic=? and d.stamp>? and s.planets='[]'
            and s.quarters>=12 and a.gaia is not null and not exists
            (select 1 from sealed_test where kic=d.kic)""",
            (k, start),
        ).fetchone()
        with c:
            c.execute("insert or ignore into considered values(?,?)", (serial, k))
            if row and int(fb.identity(["independent", k])[:8], 16) % 8 == 0:
                c.execute(
                    "insert or ignore into blind(k,digest,gaia) values(?,?,?)",
                    (k, h, row[0]),
                )


def work(c, src, kind, version):
    row = None
    if kind == "blind":
        pending = c.execute(
            "select id,k,digest from blind where doc is null order by id limit 1"
        ).fetchone()
        if not pending:
            return False
        i, k, h = pending
        row = src.execute(
            "select k,digest,data,origin from curves where k=? and digest=?", (k, h)
        ).fetchone()
        if not row:
            raise ValueError("Missing sealed input. Do not replace.")
    else:
        # Stable FIFO cursor per mission, without scanning BLOBs.
        table = "k2" if kind == "k2" else "kepler"
        prev = (
            c.execute(
                "select max(serial) from measured where mission=? and version=?",
                (table, version),
            ).fetchone()[0]
            or 0
        )
        row = src.execute(
            "select k,digest,data,origin,rowid from curves where rowid>? order by rowid limit 1",
            (prev,),
        ).fetchone()
        if not row:
            return False
        k, h = row[:2]
    raw = raw_bytes(row)
    try:
        if kind == "blind":
            rec = experiment(k, raw, i - 1)
        else:
            rec = measure(k, raw, kind, row[3])
        data = json.dumps(rec, allow_nan=False)
    except (ArithmeticError, ValueError, IndexError) as exc:
        traceback.print_exc()
        if kind == "blind":
            raise
        data = json.dumps(dict(state="invalid", error=str(exc)[:140]))
    with c:
        if kind == "blind":
            c.execute("update blind set doc=? where id=?", (data, i))
            if i % BATCH == 0:
                batch = [
                    json.loads(x)
                    for (x,) in c.execute(
                        "select doc from blind where id between ? and ? order by id",
                        (i - BATCH + 1, i),
                    )
                ]
                summary = dict(result(batch), digest=fb.identity(batch))
                c.execute(
                    "insert into cycles values(?,?,?)",
                    (i // BATCH, utc(), json.dumps(summary)),
                )
        else:
            c.execute(
                "insert into measured values(?,?,?,?,?,?,?)",
                (table, row[4], version, k, h, utc(), data),
            )
    return True


def main():
    guard = store.lock("analysis")
    c = store.database("analysis")
    c.executescript("""
        create table if not exists measured(mission text,serial int,version text,k text,digest text,stamp text,doc text,primary key(mission,version,serial));
        create index if not exists measured_time on measured(stamp);
        create table if not exists considered(arrival integer primary key,k text unique);
        create table if not exists blind(id integer primary key,k text unique,digest text,gaia text unique,doc text);
        create index if not exists pending on blind(id) where doc is null;
        create table if not exists cycles(number int primary key,stamp text,doc text);
        create table if not exists protocol(version text primary key,start text,doc text);
    """)
    plan = dict(
        files=archive_sources(
            [
                HERE / f
                for f in (
                    "explore.py",
                    "k2.py",
                    "pulse_bank.py",
                    "pulse_trial.py",
                    "brighten.py",
                )
            ]
        ),
        source=nullsearch.version(),
        batch=BATCH,
        endpoint="paired recovery, 4 shape/period strata, descriptive only",
    )
    version = fb.identity(plan)
    with c:
        c.execute(
            "insert or ignore into protocol values(?,?,?)",
            (version, utc(), json.dumps(plan)),
        )
    if c.execute("select count(*) from protocol").fetchone()[0] != 1:
        raise ValueError("Retire this blind series before changing the search")
    start = c.execute("select start from protocol").fetchone()[0]
    with (
        closing(store.read(store.path("kepler"))) as src,
        closing(store.read(store.DB)) as index,
    ):
        turn = 0
        pressure = 0
        while guard:
            if not store.writable() or store.used(c) > store.LIMITS["analysis"] * 0.96:
                store.status("analysis", "Storage pause")
                time.sleep(60)
                continue
            # Preserve normal CUDA arbitration. Slow only our own offline work when busy.
            temperature, load = map(
                float,
                subprocess.check_output(
                    [
                        "nvidia-smi",
                        "--id=0",
                        "--query-gpu=temperature.gpu,utilization.gpu",
                        "--format=csv,noheader,nounits",
                    ],
                    timeout=10,
                    text=True,
                )
                .strip()
                .split(","),
            )
            pressure = 0.75 * pressure + 0.25 * load
            if temperature >= 80:
                store.status("analysis", "Thermal pause")
                time.sleep(60)
                continue
            enroll(index, c, src, start)
            # One existing CUDA lock per job, no additional streams. Never change a production rank.
            choices = (
                "k2",
                "blind",
                "kepler",
                "kepler",
                "kepler",
                "kepler",
                "kepler",
                "kepler",
            )
            kind = choices[turn % len(choices)]
            turn += 1
            ran = False
            if kind == "k2" and store.path("k2").exists():
                with closing(store.read(store.path("k2"))) as other:
                    ran = work(c, other, "k2", version)
            if not ran and kind == "blind":
                ran = work(c, src, "blind", version)
            if not ran:
                kind = "kepler"
                ran = work(c, src, kind, version)
            if (
                not ran
                and c.execute("select 1 from blind where doc is null").fetchone()
            ):
                kind = "blind"
                ran = work(c, src, kind, version)
            cycle = c.execute(
                "select number,doc from cycles order by number desc limit 1"
            ).fetchone()
            n = c.execute("select max(id) from blind").fetchone()[0] or 0
            count = (
                n
                - c.execute("select count(*) from blind where doc is null").fetchone()[
                    0
                ]
            )
            store.status(
                "analysis",
                kind if ran else "Waiting for arrivals",
                used=store.used(c),
                processed=dict(
                    c.execute("select mission,count(*) from measured group by mission")
                ),
                enrolled=n,
                completed=count,
                batch=BATCH,
                latest=dict(json.loads(cycle[1]), number=cycle[0]) if cycle else None,
                version=version,
                promoted=False,
            )
            time.sleep((2 if pressure > 86 or temperature >= 75 else 0.2) if ran else 6)


if __name__ == "__main__":
    main()
