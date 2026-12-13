"""Conditional diagnostics at frozen timings. Never feed these into survey FDR."""
import fcntl
import hashlib
import json
import shutil
import sys
import time
import traceback

import numpy as np

from common import (DATA, HERE, ROOT, archive_sources, connect,
                    fb, sha, utc, write_json)
import transit

FOLDER = DATA / "resampling"
TRIALS = 65536
BATCH = 4096


def template(a, r):
    """Matched box contrast against nearby sidebands in each split."""
    t, y, dy, _, quarters = a
    period, epoch, duration = r["period"], r["epoch"], r["hours"] / 24
    depth = float(r["training"]["depth"]) * 1e-6
    if not (0 < depth < 1 and 0 < duration < period / 4 and np.isfinite(epoch)
            and np.isfinite(a[[0, 1, 2, 4]]).all() and (dy > 0).all()
            and (np.diff(quarters) >= 0).all()):
        raise ValueError("Invalid series or template")
    x = np.abs((t - epoch + period / 2) % period - period / 2) / duration
    late = quarters > transit.PARAMS["last_training_quarter"]
    w = np.zeros_like(t, dtype=float)
    inj = np.zeros_like(w)
    for part in (~late, late):
        center, side = part & (x <= .5), part & (x >= 1) & (x <= 2)
        if min(center.sum(), side.sum()) < 5:
            raise ValueError("Insufficient sideband or transit coverage")
        wc, ws = [np.sum(1 / dy[mask]**2) for mask in (center, side)]
        scale = np.sqrt(1 / wc + 1 / ws)
        w[center] = 1 / (dy[center] * wc * scale)
        w[side] = -1 / (dy[side] * ws * scale)
        inj[center] = w[center] * depth / dy[center]
    # Transfer a sparse template once. Every source cadence remains available.
    _, start, group, size = np.unique(quarters, return_index=True,
                                      return_inverse=True, return_counts=True)
    j = np.flatnonzero(w)
    pos = np.column_stack((j, start[group[j]], size[group[j]], late[j]))
    return (np.ascontiguousarray((1-y)/dy, dtype=np.float64), w[j], inj[j],
            np.ascontiguousarray(pos, dtype=np.int32))


def residual_donors(a, event, z, seed):
    """Replace predicted event windows only in the donor pool, within quarter."""
    t, q = a[0], a[4]
    p, epoch = event["period"], event["epoch"]
    guard = .75 * event["hours"] / 24 + .5 * .0204336
    masked = np.abs((t - epoch + p/2) % p - p/2) <= guard
    rng = np.random.default_rng(seed ^ 0x3EF17)
    corrected = z.copy()
    for quarter in np.unique(q):
        idx = np.flatnonzero(q == quarter)
        gaps = np.diff(t[idx]) > .04
        bad = masked[idx]
        if not bad.any():
            continue
        # Fill missing runs with intact, unmasked blocks. Never cross a gap,
        # a quarter boundary or the split. Always read original donors.
        breaks = np.flatnonzero(gaps | (bad[1:] != bad[:-1])) + 1
        runs = np.split(idx, breaks)
        clean = [r for r in runs if not masked[r[0]]]
        if not clean:
            raise ValueError("No off-event donors")
        longest = min(48, max(map(len, clean)))
        choices = {}
        for run in runs:
            if not masked[run[0]]:
                continue
            for start in range(0, len(run), longest):
                chunk = run[start:start+longest]
                n = len(chunk)
                if n not in choices:
                    choices[n] = np.concatenate([r[:len(r)-n+1] for r in clean if len(r) >= n])
                j = rng.choice(choices[n])
                corrected[chunk] = z[j:j+n]
    return corrected, int(masked.sum())


def draw_pair(arrays, corrected, seed, trials=TRIALS, streams=2):
    import cupy as cp
    kernel = cp.RawKernel((HERE / "resample.cu").read_text(), "resample")
    kernel.compile()
    original, *shared = [cp.asarray(a) for a in arrays]
    series = (original, cp.asarray(corrected))
    work = [cp.cuda.Stream(non_blocking=True) for _ in range(streams)]
    out = cp.empty((2, BATCH, 4), dtype=cp.float64)
    scores = np.empty((2, 2*trials+1, 4))
    cp.cuda.get_current_stream().synchronize()
    with (DATA / "cuda.lock").open("a") as lock:
        for first in range(0, scores.shape[1], BATCH):
            n = min(BATCH, scores.shape[1]-first)
            while True:
                try:
                    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except BlockingIOError:
                    time.sleep(.02)
            try:
                for i, z in enumerate(series):
                    kernel((n,), (256,), (z, *shared, np.int32(len(arrays[1])),
                           np.uint32(seed), np.int32(first), np.int32(trials), out[i]),
                           stream=work[i % streams])
                for stream in work:
                    stream.synchronize()
                scores[:,first:first+n] = out[:,:n].get()
            finally:
                fcntl.flock(lock, fcntl.LOCK_UN)
            time.sleep(.005)
    if not np.isfinite(scores).all():
        raise ValueError("Invalid CUDA scores")
    return scores


def summarize(scores, residual):
    n = (len(scores)-1)//2
    result = dict(observed=scores[0,:2].tolist(), inverted=(-scores[0,:2]).tolist(),
                  draws_sha256=hashlib.sha256(scores.astype("<f8").tobytes()).hexdigest(),
                  residual_sha256=hashlib.sha256(residual.astype("<f8").tobytes()).hexdigest())
    for name, rows, clean in zip(("quarter_shift", "moving_block"),
                                 np.split(scores[1:], 2), np.split(residual[1:], 2)):
        hits = int((rows[:,:2].min(axis=1) >= min(result["observed"])).sum())
        result[name] = dict(n=n, exceedances=hits, conditional_tail=(hits+1)/(n+1),
                            retained_above_5=int((rows[:,:2].min(axis=1) >= 5).sum()),
                            residual_above_5=int((clean[:,:2].min(axis=1) >= 5).sum()),
                            residual_injected_above_5=int((clean[:,2:].min(axis=1) >= 5).sum()))
    return result


def analyze(doc, path, source):
    import gpu, science, screen
    r = doc["result"]
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != r["sha256"]:
        raise ValueError("Changed shortlist data")
    a, _, _, _ = screen.unpack(str(r["kic"]), raw)
    if r.get("planets"):
        a, _ = science.subtract(a, r["planets"])
    seed = int(r["sha256"][:8], 16)
    def check(event, series, name):
        arrays = template(series, event)
        residual, replaced = residual_donors(series, event, arrays[0], seed)
        result = summarize(*draw_pair(arrays, residual, seed))
        result["replaced"] = replaced
        return dict(branch=name, period=event["period"], epoch=event["epoch"],
                    hours=event["hours"], injection_ppm=event["training"]["depth"],
                    result=result)

    checks = []
    if not r["flags"]:
        path_name = r.get("path", "Direct")
        data = gpu.conditioned(a, r["primary"]) if path_name == "Masked" else a
        checks.append(check(r, data, path_name))
    if r.get("extended") and not r["extended"]["flags"]:
        # Extended candidates were fitted on the unmasked curve.
        checks.append(check(r["extended"], a, "Long period"))
    if not checks:
        raise ValueError("No eligible periodic signal")
    return dict(kic=str(r["kic"]), curve=r["sha256"], source=source, seed=seed,
                versions=fb.versions(), signals=checks,
                interpretation="Fixed ephemeris only. Not a survey p-value or independent confirmation.")


def main():
    FOLDER.mkdir(exist_ok=True)
    source = archive_sources([HERE / name for name in
                              ("resample.py", "resample.cu", "screen.py", "gpu.py",
                               "science.py", "../engine/transit.py")])
    import cupy
    source = dict(files=source, fnp=sha(next((HERE.parent / "fnp/fnp_python").glob("*.so"))),
                  cupy=cupy.__version__, dependencies=fb.versions())
    if len(sys.argv) == 3 and sys.argv[1] == "verify":
        digest = sys.argv[2]
        if len(digest) != 64 or not all(ch in "0123456789abcdef" for ch in digest):
            raise ValueError("Invalid report digest")
        report = fb.read(FOLDER / (digest + ".json"))
        if fb.identity(report) != digest or report["source"] != source:
            raise ValueError("Report or implementation changed")
        key = report["screen"]
        row = connect().execute("select doc from screens where id=?", (key,)).fetchone()
        doc = json.loads(row[0])
        if fb.identity(doc) != key:
            raise ValueError("Screen changed")
        result = analyze(doc, DATA / "shortlist" / (key + ".fits"), source)
        if dict(result, screen=key, created=report["created"]) != report:
            raise ValueError("Result changed")
        print("Reproduced", digest)
        return
    if len(sys.argv) != 1:
        raise SystemExit("Usage: resample.py [verify DIGEST]")
    lock = (FOLDER / "worker.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    c = connect()
    c.execute("""create table if not exists diagnostics(
              screen text primary key, version text, stamp text, digest text, error text, due real)""")
    version = fb.identity(source)
    while True:
        if shutil.disk_usage(ROOT).free < 120 * 2**30:
            time.sleep(120)
            continue
        row = c.execute("""select s.id,s.doc from screens s left join diagnostics d
            on s.id=d.screen where s.trials>0
            and ((s.promoted and not s.audit) or exists(select 1 from profiles p
              where p.kic=s.kic and json_extract(payload,'$.extended') is not null))
            and (d.screen is null or d.version!=? or (d.error is not null and d.due<=?))
            order by exists(select 1 from statistics t join records r using(id)
              where t.kic=s.kic and r.review=1) desc, s.stamp desc limit 1""",
            (version, time.time())).fetchone()
        if not row:
            time.sleep(30)
            continue
        key, raw = row
        error = digest = None
        try:
            doc = json.loads(raw)
            if fb.identity(doc) != key:
                raise ValueError("Changed screening report")
            report = analyze(doc, DATA / "shortlist" / (key + ".fits"), source)
            report.update(screen=key, created=utc())
            digest = fb.identity(report)
            write_json(FOLDER / (digest + ".json"), report)
            print("Resampled", report["kic"], digest, flush=True)
        except Exception as exc:
            traceback.print_exc()
            error = str(exc)[:160]
        with c:
            c.execute("insert or replace into diagnostics values(?,?,?,?,?,?)",
                      (key, version, utc(), digest, error, time.time()+3600))
        time.sleep(.25 if not error else 5)


if __name__ == "__main__":
    main()
