"""Local, paired Kepler search experiment. Run from an isolated research directory."""

from pathlib import Path
import fcntl
import hashlib
import json
import os
import sqlite3
import sys
import time
import numpy as np
import batman
from common import DATA, DB, sha
import screen
import reserve

N = 32
PERIOD_TOLERANCE = 0.0002


def freeze():
    # Keep one immutable link to each measured prefix for independent replay.
    inputs = Path("inputs")
    inputs.mkdir(exist_ok=True)
    rows = []
    db = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    for item in reserve.inventory():
        group, planets = db.execute(
            "select program,planets from stars where kic=?", (item.kic,)
        ).fetchone()
        if json.loads(planets):
            continue
        a = screen.unpack(item.kic, item.read())[0]
        if min((a[4] <= 11).sum(), (a[4] > 11).sum()) < 10000:
            continue
        dest = inputs / item.digest
        if not dest.exists():
            os.link(item.path, dest)
        rows.append(dict(kic=item.kic, program=group, sha256=item.digest))
        if len(rows) == N:
            break
    assert len(rows) == len({r["kic"] for r in rows}) == N
    with open("targets.json", "x") as f:
        json.dump(rows, f, indent=2)


def synthetic(a, kic, index):
    """Long-cadence, limb-darkened, circular solar-density injection."""
    rng = np.random.default_rng(
        int(hashlib.sha256(("reserve-v1/" + kic).encode()).hexdigest()[:16], 16)
    )
    p = batman.TransitParams()
    p.per = float(np.exp(rng.uniform(np.log(1.5), np.log(35))))
    p.t0 = a[0, 0] + rng.uniform(0, p.per)
    p.a = 4.2083 * p.per ** (2 / 3)
    p.inc = float(np.degrees(np.arccos(rng.uniform(0.05, 0.85) / p.a)))
    p.ecc = 0.0
    p.w = 90.0
    p.u = [0.38, 0.24]
    p.limb_dark = "quadratic"
    area = [100, 250, 500, 1000][index % 4]
    p.rp = np.sqrt(area * 1e-6)
    y = batman.TransitModel(
        p, np.ascontiguousarray(a[0]), exp_time=0.0204336, supersample_factor=13
    ).light_curve(p)
    out = a.copy()
    out[1] *= y
    out[3] *= y
    return out, dict(
        period=p.per,
        epoch=p.t0,
        area_ppm=area,
        inc=p.inc,
        peak_ppm=float((1 - y.min()) * 1e6),
    )


def data(row, index, mode):
    k = row["kic"]
    path = Path("inputs") / row["sha256"]
    assert sha(path) == path.name
    a = screen.unpack(k, path.read_bytes())[0]
    if mode == "inverted":
        a[1] = 2 - a[1]
        return a, None
    if mode == "injected":
        return synthetic(a, k, index)
    if mode == "original":
        return a, None
    raise ValueError(mode)


def gtls_search(train):
    import cupy as cp
    from gputls import gtls

    with (DATA / "cuda.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        cp.get_default_memory_pool().set_limit(size=1400 * 2**20)
        start = time.perf_counter()
        p, s = gtls(*train[:3], verbose=False).power(
            period_min=0.7, period_max=60, fast=True
        )
        cp.cuda.Device().synchronize()
        peaks = []
        s = s.copy()
        for _ in range(6):
            best = float(p[np.nanargmax(s)])
            peaks.append(best)
            s[abs(p - best) < 0.003 * best] = -np.inf
        return peaks, time.perf_counter() - start, len(p)


def evaluate(row, index, method, mode):
    a, truth = data(row, index, mode)
    early = a[:, a[4] <= 11]
    if method == "gtls":
        peaks, seconds, count = gtls_search(early)
    else:
        import gpu

        start = time.perf_counter()
        if method == "filtered":
            from filtering import transform

            early = transform(early)
        elif method != "station":
            raise ValueError(method)
        peaks, _, count = gpu.survey(early)
        seconds = time.perf_counter() - start
    # All three methods pass six peaks to the same unchanged, unfiltered CPU check.
    start = time.perf_counter()
    fit = screen.evaluate(a, peaks, polish=True)
    err = lambda p: abs(p / truth["period"] - 1) < PERIOD_TOLERANCE
    return dict(
        kic=row["kic"],
        method=method,
        mode=mode,
        truth=truth,
        peaks=peaks,
        search_s=seconds,
        trials=count,
        fit_s=time.perf_counter() - start,
        first=err(peaks[0]) if truth else None,
        six=any(err(p) for p in peaks) if truth else None,
        recovered=err(fit["period"]) and not fit["flags"] if truth else None,
        accepted=not fit["flags"],
        fit=fit,
    )


def run(method, mode):
    rows = json.loads(Path("targets.json").read_text())
    path = Path(f"{method}-{mode}.jsonl")
    prev = (
        [json.loads(line) for line in path.read_text().splitlines()]
        if path.exists()
        else []
    )
    assert [r["kic"] for r in prev] == [r["kic"] for r in rows[: len(prev)]]
    with path.open("a") as out:
        for i, row in enumerate(rows[len(prev) :], len(prev)):
            r = evaluate(row, i, method, mode)
            print(json.dumps(r, allow_nan=False), file=out, flush=True)
            print(method, mode, i + 1, round(r["search_s"], 3), flush=True)
            time.sleep(0.4)


if __name__ == "__main__":
    if sys.argv[1] == "freeze":
        freeze()
    else:
        for mode in sys.argv[2:]:
            run(sys.argv[1], mode)
