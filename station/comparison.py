"""Frozen, prospective paired comparison. Never mutates the catalogue or elevates a lead."""

import hashlib, json, math, subprocess, time, zlib
import numpy as np
import reservoir as store
import pulse_trial as trial
import pulse_v2 as pv
import screen
from common import DATA, HERE, DB, utc, fb, write_json
from comparison_stats import quantify, identity, correct

PLAN = dict(
    hosts=3200,
    signals=2200,
    alpha=0.01,
    gain=0.03,
    upper_limit=0.001,
    max_loss=0.05,
    look="one final analysis, no interim outcomes, new protocol required on any method change",
    assignment="first eligible post-lock appearances by curve rowid. Gaia and KIC unique. Exclude legacy allocation and previous tests",
    controls="unchanged and moving-block or quarter shift per host, alternating evolving spots and heartbeat binaries",
    success="exact paired one-sided test, absolute gain, no more alias and contaminant passes, group loss limit, one-sided 95% control bound",
    selection="one prediction per arm from Q1-11, Q12+ held out, same weights, support and thresholds",
    authorization="research only, manual review and independent raw audit required even on success",
)


def fit_data(raw, k, change=None):
    a = []

    def apply(h, d):
        if change:
            change(d)
        a.append(pv.series(d))

    screen.unpack(k, raw, apply)
    return a[0]


def stress(d, truth, kind):
    t = d["TIME"].astype(float)
    m = np.isfinite(t)
    t = t[m]
    # Slowly changing spot coverage, differential rotation and beat frequencies,
    # or a sharply peaked asymmetric eccentric-binary proxy with several harmonics.
    x = 2 * np.pi * t / truth["sinusoid"] + truth["phase"]
    if kind == "spots":
        y = (
            (0.7 + 0.45 * np.sin(0.106 * x)) * np.sin(x + 0.65 * np.sin(0.17 * x))
            + 0.55 * np.cos(1.037 * x + 0.5)
            + 0.3 * np.sin(2.1 * x)
        )
    else:
        phase = ((x / 2 / np.pi + 0.5) % 1) - 0.5
        y = (
            2 * np.exp(-0.5 * (phase / 0.043) ** 2) * (1 - 11 * phase)
            - 0.38 * np.cos(2 * x)
            + 0.24 * np.sin(3 * x)
            + 0.12 * np.cos(5 * x)
        )
    for col, scale in [("SAP_FLUX", 0.85), ("PSF_FLAT_FLUX", 1)]:
        d[col][m] *= 1 + truth["amplitude"] * scale * y


def surrogate(a, seed, block):
    rng = np.random.default_rng(seed)
    out = a.copy()
    for q in np.unique(a[4]):
        ids = np.flatnonzero(a[4] == q)
        n = len(ids)
        if block:
            shifts = rng.integers(0, n, size=math.ceil(n / 144))
            j = (shifts[:, None] + np.arange(144)[None, :]).ravel()[:n] % n
        else:
            j = np.roll(np.arange(n), int(rng.integers(1, n)))
        # Shift PSF, aperture and their uncertainty together, keeping cadence gaps.
        for i in (1, 2, 3):
            out[i, ids] = a[i, ids[j]]
    return out


def experiment(raw, k, a, i):
    err = float(np.median(a[2, a[4] <= pv.bank.SPLIT]))
    truth = trial.challenge(dict(kic=k, index=trial.NOISE + i), err)
    mode = "spots" if (i // 2) % 2 == 0 else "binary"

    def run(b):
        x = pv.compare(b)
        if "skip" in x:
            # An injection cannot silently remove an already admitted host.
            raise ValueError("lost post-injection coverage")
        return x

    rec = dict(
        truth=truth,
        edges=a[0, [0, -1]].tolist(),
        unchanged=run(a),
        surrogate=run(surrogate(a, truth["seed"], i % 2 == 0)),
        noise="block" if i % 2 == 0 else "shift",
    )
    rec[mode] = run(fit_data(raw, k, lambda d: stress(d, truth, mode)))
    if i < PLAN["signals"]:
        rec["signal"] = run(
            fit_data(raw, k, lambda d: trial.inject(d, "signal", truth))
        )
    return rec


def old_hosts(c):
    prior = set(
        str(x["kic"])
        for x in json.loads((DATA / "balanced-v2/roster.json").read_bytes())["plan"][
            "rows"
        ]
    )
    prior.update(
        map(str, json.loads((DATA / "blind-noise-v1/roster.json").read_bytes()))
    )
    prior.update(p.stem for p in (DATA / "blind-timing").glob("*.done"))
    prior.update(("3342467", "8805426", "6271633", "7943535", "8462852"))
    for table in ("screens", "dispatch", "sealed_test", "trials", "statistics"):
        prior.update(str(k) for (k,) in c.execute("select kic from " + table))
    return prior


def seal(c, index):
    import cupy as cp
    from common import sha

    files = {
        str(p.relative_to(HERE.parent)): sha(p)
        for folder in (HERE, HERE.parent / "engine")
        for p in sorted(folder.iterdir())
        if p.suffix in (".py", ".cu", ".lock", ".in", ".txt")
    }
    key = dict(
        plan=PLAN,
        files=files,
        deps=fb.versions(),
        cupy=cp.__version__,
        driver=cp.cuda.runtime.driverGetVersion(),
        runtime=cp.cuda.runtime.runtimeGetVersion(),
        fft=sha(next((HERE.parent / "fft").glob("libcufft.so.11"))),
        arrays=sha(next((HERE.parent / "fnp/fnp_python").glob("*.so"))),
    )
    current = c.execute("select version,start from protocol").fetchone()
    digest = identity(key)
    if current:
        if current[0] != digest:
            raise RuntimeError("Frozen comparison changed")
        return current[1], digest
    prior = old_hosts(index)
    ids = [
        (k, g)
        for k, g in index.execute("select kic,gaia from coverage")
        if str(k) in prior
    ]
    start = utc()
    protocol = dict(
        **key,
        start=start,
        excluded=identity(sorted(ids)),
        revision=(HERE.parent / "REVISION").read_text().strip(),
    )
    with c:
        c.executemany("insert or ignore into exclusions values(?,?)", ids)
        c.execute(
            "insert into protocol values(?,?,?)", (digest, start, json.dumps(protocol))
        )
    write_json(store.HOME / "protocol.json", protocol)
    return start, digest


def enroll(c, index, source, start):
    # Lock only for a small metadata transaction, never for a fetch or GPU work.
    with store.admission():
        last = c.execute("select n from cursor").fetchone()[0]
        ready = source.execute(
            """select rowid,k,digest from curves where rowid>? and origin='rolling'
                         and stamp>? order by rowid limit 96""",
            (last, start),
        ).fetchall()
        with c:
            for serial, k, h in ready:
                if int(identity(["independent", k])[:8], 16) % 8 in (1, 2):
                    row = index.execute(
                        """select a.gaia from coverage a join stars s using(kic)
                       join dispatch d using(kic) where a.kic=? and d.stamp>? and s.quarters>=12
                       and s.planets='[]' and a.gaia like 'Gaia DR3 %' and not exists
                       (select 1 from sealed_test where kic=a.kic)""",
                        (k, start),
                    ).fetchone()
                    if (
                        row
                        and not c.execute(
                            "select 1 from exclusions where gaia=? or k=?", (row[0], k)
                        ).fetchone()
                    ):
                        c.execute(
                            "insert or ignore into hosts(serial,k,gaia,digest) values(?,?,?,?)",
                            (serial, k, row[0], h),
                        )
            if ready:
                c.execute("update cursor set n=?", (ready[-1][0],))


def init():
    c = store.database("comparison")
    c.executescript("""
        create table if not exists protocol(version text primary key,start text,doc text);
        create table if not exists exclusions(k text primary key,gaia text);
        create index if not exists excluded on exclusions(gaia);
        create table if not exists cursor(n integer);
        insert into cursor select 0 where not exists (select 1 from cursor);
        create table if not exists hosts(serial integer primary key,k text unique,gaia text unique,
            digest text unique,eligible integer,record text);
        create index if not exists pending on hosts(serial) where record is null;
        create table if not exists final(digest text primary key,summary text);
    """)
    return c


def run():
    guard = store.lock("comparison")
    c = init()
    index = store.read(DB)
    source = store.read(store.path("kepler"))
    start, version = seal(c, index)
    if c.execute("select 1 from final").fetchone():
        return
    while guard:
        done, skipped, pending = c.execute(
            "select count(eligible),count(*) filter(where eligible=0),count(*) filter(where record is null) from hosts"
        ).fetchone()
        n = done - skipped

        def report(state, n=n, skipped=skipped, pending=pending, **more):
            store.status(
                "comparison",
                state,
                version=version,
                completed=n,
                skipped=skipped,
                goal=PLAN["hosts"],
                start=start,
                waiting=pending,
                promoted=False,
                **more,
            )

        if n >= PLAN["hosts"]:
            rows = [
                json.loads(x[0])
                for x in c.execute(
                    "select record from hosts where eligible=1 order by serial"
                )
            ]
            result = quantify(rows, PLAN)
            audited = 0
            for i, r in enumerate(rows):
                different = (
                    "signal" in r
                    and len(
                        {
                            correct(r["signal"][m], r["truth"], r["edges"])
                            for m in ("baseline", "candidate")
                        }
                    )
                    > 1
                )
                if i % 20 and not different:
                    continue
                report("Raw replay audit", audited=audited)
                while (
                    int(
                        float(
                            subprocess.check_output(
                                [
                                    "nvidia-smi",
                                    "--id=0",
                                    "--query-gpu=temperature.gpu",
                                    "--format=csv,noheader,nounits",
                                ],
                                text=True,
                            ).strip()
                        )
                    )
                    >= 75
                ):
                    time.sleep(60)
                item = source.execute(
                    "select data from curves where digest=?", (r["digest"],)
                ).fetchone()
                raw = zlib.decompress(item[0])
                if hashlib.sha256(raw).hexdigest() != r["digest"]:
                    raise ValueError("Audit identity")
                k = r["kic"]
                rerun = experiment(raw, k, fit_data(raw, k), i)
                if identity(rerun) != identity({key: r[key] for key in rerun}):
                    raise ValueError("Audit mismatch")
                audited += 1
                time.sleep(0.6)
            with c:
                c.execute(
                    "update hosts set record=? where record is null",
                    (json.dumps(dict(skip="beyond fixed sample")),),
                )
                c.execute(
                    "insert into final values(?,?)",
                    (identity(rows), json.dumps(result)),
                )
            report("Closed", summary=result, audited=audited)
            return
        if not store.writable() or store.used(c) > store.LIMITS["comparison"] * 0.95:
            report("Storage pause")
            time.sleep(90)
            continue
        temp, load = map(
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
            .splitlines()[0]
            .split(","),
        )
        if temp >= 75:
            report("Thermal pause")
            time.sleep(45)
            continue
        if pending < 128:
            enroll(c, index, source, start)
        row = c.execute(
            "select serial,k,gaia,digest from hosts where record is null order by serial limit 1"
        ).fetchone()
        if not row:
            report("Waiting for new hosts")
            time.sleep(8)
            continue
        report("Blind comparison")
        serial, k, g, h = row
        found = source.execute(
            "select data from curves where rowid=? and digest=? and k=?", (serial, h, k)
        ).fetchone()
        if not found:
            raise ValueError("Lost study input")
        raw = zlib.decompress(found[0])
        if hashlib.sha256(raw).hexdigest() != h:
            raise ValueError("Changed input")
        a = fit_data(raw, k)
        eligible = pv.coverage(a)
        rec = experiment(raw, k, a, n) if eligible else dict(skip="coverage")
        with c:
            c.execute(
                "update hosts set eligible=?,record=? where serial=?",
                (
                    int(eligible),
                    json.dumps(
                        dict(rec, kic=k, gaia=g, digest=h, bytes=len(raw)),
                        allow_nan=False,
                    ),
                    serial,
                ),
            )
        time.sleep(4 if load > 85 else 0.6)


if __name__ == "__main__":
    try:
        run()
    except Exception:
        store.status("comparison", "Stopped for integrity check", promoted=False)
        raise
