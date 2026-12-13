"""One reproducibly randomized challenge per real star. Never enter the observing queue."""

import hashlib, io, sys, shutil, traceback, time, json, fcntl
from importlib.metadata import version
import numpy as np
import batman
from astropy.io import fits
from common import DATA, HERE, ROOT, atomic_write, connect, fb, utc, sha, get, write_json
import screen, reserve, transit, vetting
from archive import KOI, TCE

KINDS = (
    "planet",
    "inverse",
    "planet",
    "scramble",
    "planet",
    "block",
    "binary",
    "blend",
)
NULL = ("inverse", "scramble", "block")


def seed_for(k):
    return int(hashlib.sha256(("fOrbit-1/" + k).encode()).hexdigest()[:15], 16)


def score(r):
    # One statistic per star after the entire conditional search.
    return max(
        [0.0]
        + [
            min(v["training"].get("snr") or 0, v["holdout"].get("snr") or 0)
            for v in (r, r.get("extended"))
            if v and v.get("period") and not v["flags"]
        ]
    )


def simulate(data, kind, seed, star):
    rng = np.random.default_rng(seed)
    t = data["TIME"].astype(float)
    cols = ["PSF_FLAT_FLUX", "SAP_FLUX"]
    if kind in NULL:
        for q in np.unique(data["QUARTER"]):
            valid = (
                (data["QUARTER"] == q)
                & (data["SAP_QUALITY"] == 0)
                & (data["FLATTEN_MASK"] == 0)
                & np.isfinite(t + data["PSF_FLAT_FLUX"])
                & (data["PSF_FLAT_FLUX"] > 0)
            )
            idx = np.flatnonzero(valid)
            if len(idx) < 100:
                continue
            # Keep gaps and flags fixed. Use a separate phase rotation per quarter or a
            # circular moving-block bootstrap (48 long cadences). Use the same map in both apertures.
            if kind == "scramble":
                src = np.roll(idx, int(rng.integers(0, len(idx))))
            elif kind == "block":
                starts = rng.integers(0, len(idx), size=(len(idx) + 47) // 48)
                src = idx[
                    ((starts[:, None] + np.arange(48)) % len(idx)).ravel()[: len(idx)]
                ]
            for col in cols:
                x = data[col]
                x[idx] = (
                    2 * np.nanmedian(x[idx]) - x[idx] if kind == "inverse" else x[src]
                )
        return dict(block_cadences=48 if kind == "block" else None)
    p = batman.TransitParams()
    p.per = float(np.exp(rng.uniform(np.log(1.2), np.log(200))))
    p.t0 = float(np.nanmin(t) + rng.uniform(0, p.per))
    mass, radius = star["mass"], star["radius"]
    prior = not (mass and radius and 0.08 < mass < 3 and 0.1 < radius < 3)
    if prior:
        mass = radius = 0.45 if star["red"] else 1.0
    p.a = float(4.2083 * p.per ** (2 / 3) * mass ** (1 / 3) / radius)
    rp = float(rng.choice([1.0, 1.5, 2.0, 3.0, 4.0, 6.0]))
    p.rp = (
        rp * 0.0091577 / radius if kind == "planet" else float(rng.uniform(0.12, 0.35))
    )
    if p.a < 1.7:
        return dict(skipped="orbit intersects stellar surface")
    p.ecc = float(min(rng.beta(0.9, 3.5), 1 - 1.5 / p.a))
    p.w = float(rng.uniform(0, 360))
    impact = float(rng.uniform(0.02, 0.98))
    p.inc = float(
        np.degrees(
            np.arccos(
                impact * (1 + p.ecc * np.sin(np.deg2rad(p.w))) / (p.a * (1 - p.ecc**2))
            )
        )
    )
    p.u = [0.38, 0.24]
    p.limb_dark = "quadratic"
    ok = np.isfinite(t)
    times = np.ascontiguousarray(t[ok])
    profile = 1 - batman.TransitModel(
        p, times, exp_time=0.0204336, supersample_factor=9
    ).light_curve(p)
    dilution = float(np.clip(star["crowd"] or 0.85, 0.05, 1))
    if kind != "planet":
        p.fp = 0.35 * p.rp**2
        p.t_secondary = batman.TransitModel(p, times).get_t_secondary(p)
        profile += (
            1
            + p.fp
            - batman.TransitModel(
                p,
                times,
                transittype="secondary",
                exp_time=0.0204336,
                supersample_factor=9,
            ).light_curve(p)
        )
        if kind == "blend":
            dilution = float(rng.uniform(0.003, 0.06))
    data[cols[0]][ok] *= 1 - dilution * profile
    data[cols[1]][ok] *= 1 - min(1, dilution * (3 if kind == "blend" else 1)) * profile
    return dict(
        period=p.per,
        epoch=p.t0,
        inc=p.inc,
        omega=p.w,
        ecc=p.ecc,
        impact=impact,
        mass=mass,
        stellar_radius=radius,
        assumed=prior,
        radius=rp if kind == "planet" else None,
        radius_ratio=p.rp,
        dilution=dilution,
        peak_ppm=float(profile.max() * dilution * 1e6),
    )


def run(raw, star, seed, kind, pool=None, grid=screen.gpu.GRID_VERSION):
    params = {}
    saved = []

    def transform(h, data):
        params.update(simulate(data, kind, seed, star))
        saved.append((h[0].header.copy(), h[1].header.copy(), data))

    r = screen.propose(
        star["kic"],
        raw,
        group=star["program"],
        known=star["planets"],
        transform=transform,
        grid_version=grid,
    )
    passed = score(r) > 0
    recovered = None
    if kind == "planet" and "period" in params:
        recovered = any(
            abs(v["period"] / params["period"] - 1) < 0.0002
            for v in (r, r.get("extended"))
            if v and v.get("period") and not v["flags"]
        )
    item = dict(
        star=star,
        kind=kind,
        seed=seed,
        params=params,
        sha256=r["sha256"],
        grid=grid,
        url=r["url"],
        bytes=r["bytes"],
        trials=r["trials"],
        score=score(r),
        passed=passed,
        recovered=recovered,
        cpu=None,
        paths={
            k: {
                field: r[k].get(field)
                for field in ("period", "training", "holdout", "flags")
            }
            for k in ("primary", "masked", "extended")
            if k in r
        },
    )

    if passed and not r["flags"] and r["period"] <= 25:
        if pool:
            return pool.submit(confirm, item, saved[0])
        return confirm(item, saved[0])
    return item


def confirm(item, table):
    h0, h1, a = table
    buf = io.BytesIO()
    fits.HDUList([fits.PrimaryHDU(header=h0), fits.BinTableHDU(a, header=h1)]).writeto(
        buf, checksum=True
    )
    buf.seek(0)
    files = fb.files(dict(koi=get(KOI, "csv"), tce=get(TCE, "csv")))
    rr = transit.analyze(
        dict(files, curve=buf), dict(kic=int(item["star"]["kic"]), mode="observed")
    )
    item["cpu"] = {k: rr.get(k) for k in ("status", "flags", "period", "score")}
    if rr["status"] == "Needs review":
        # Keep the blind CPU decision and the extra review gate separate.
        item["vetting"] = vetting.assess(a, rr["period"], rr["hours"], rr["epoch"])
        item["vetting"]["source"] = VET_SOURCE
    return item


VET_SOURCE = sha(HERE / "vetting.py")


def publish(c, result, meta):
    k = result["star"]["kic"]
    kind = result["kind"]
    result.update(version=fb.identity(meta))
    with c:
        c.execute(
            "insert or ignore into trials values(?,?,?,?,?,?,?,?)",
            (
                k,
                kind,
                result["seed"],
                utc(),
                result["score"],
                result["passed"],
                result["recovered"],
                json.dumps(result, allow_nan=False),
            ),
        )
    print(k, kind, result["passed"], result["recovered"], flush=True)


def main(c):
    lock = (DATA / "calibrate.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    meta = dict(
        **screen.snapshot(),
        script=sha(HERE / "calibrate.py"),
        vetting=VET_SOURCE,
        batman=version("batman-package"),
    )
    dest = DATA / "versions" / fb.identity(meta)
    dest.mkdir(parents=True, exist_ok=True)
    if not (dest / "calibrate.py").exists():
        atomic_write(dest / "calibrate.py", (HERE / "calibrate.py").read_bytes())
    if not (dest / "vetting.py").exists():
        atomic_write(dest / "vetting.py", (HERE / "vetting.py").read_bytes())
    if sha(dest / "vetting.py") != VET_SOURCE:
        raise ValueError("Vetting source changed")
    write_json(dest / "manifest.json", meta)
    from concurrent.futures import ThreadPoolExecutor, Future, wait, FIRST_COMPLETED

    pool = ThreadPoolExecutor(max_workers=3, thread_name_prefix="control")
    pending = {}
    done = {r[0] for r in c.execute("select kic from trials")}
    failed_until = {}
    while True:
        # Only the main thread holds a CUDA context or writes SQLite. A bounded
        # set of slower independent CPU searches can run while it screens.
        if len(pending) >= 6:
            wait(pending, return_when=FIRST_COMPLETED)
        for task in tuple(pending):
            if task.done():
                tk = pending.pop(task)
                try:
                    publish(c, task.result(), meta)
                    done.add(tk)
                    failed_until.pop(tk, None)
                except Exception:
                    traceback.print_exc()
                    failed_until[tk] = time.time() + 1800
        now = time.time()
        busy = done | set(pending.values())
        items = reserve.inventory()
        item = next(
            (i for i in items if i.kic not in busy and failed_until.get(i.kic, 0) <= now),
            None,
        )
        if not item or shutil.disk_usage(ROOT).free < 120 * 2**30:
            time.sleep(15)
            continue
        k = item.kic
        row = c.execute(
            "select a.kic,a.red,a.crowd,a.program,a.planets,v.details,v.bucket from stars a join coverage v using(kic) where kic=?",
            (k,),
        ).fetchone()
        if not row:
            time.sleep(5)
            continue
        star = dict(row)
        details = json.loads(star.pop("details"))
        star["planets"] = json.loads(star["planets"])
        star.update(radius=details.get("radius"), mass=details.get("mass"))
        seed = seed_for(k)
        kind = KINDS[seed % len(KINDS)]
        start = time.monotonic()
        try:
            raw = item.read()
        except FileNotFoundError:
            continue
        try:
            result = run(raw, star, seed, kind, pool)
            if isinstance(result, Future):
                pending[result] = k
            else:
                publish(c, result, meta)
                done.add(k)
        except Exception:
            traceback.print_exc()
            time.sleep(20)
            failed_until[k] = time.time() + 1800
        # Cede the CUDA lock between sweeps, cap wall duty and yield on storage pressure.
        time.sleep(max(0.25, 0.45 * (time.monotonic() - start)))


def replay(c, k):
    row = c.execute("select doc from trials where kic=?", (k,)).fetchone()
    if not row:
        raise ValueError("No trial")
    r = json.loads(row[0])
    dest = DATA / "versions" / r["version"]
    meta = json.loads((dest / "manifest.json").read_text())
    if (
        fb.identity(meta) != r["version"]
        or meta["script"] != sha(dest / "calibrate.py")
        or meta["batman"] != version("batman-package")
        or meta["fnp"] != screen.snapshot()["fnp"]
        or meta["versions"] != fb.versions()
    ):
        raise ValueError("Use archived version")
    if "vetting" in meta and (
        meta["vetting"] != VET_SOURCE or sha(dest / "vetting.py") != VET_SOURCE
    ):
        raise ValueError("Use archived vetting source")
    raw = screen.fetch(k)[0]
    if hashlib.sha256(raw[: r["bytes"]]).hexdigest() != r["sha256"]:
        raise ValueError("Different observation")
    # Re-run this protocol against current code and the verified historical manifest.
    for name, digest in meta["source"].items():
        if sha(DATA / "versions" / fb.identity(meta["source"]) / name) != digest:
            raise ValueError("Missing archived source")
    fresh = run(
        raw, r["star"], r["seed"], r["kind"], grid=r.get("grid", screen.gpu.LEGACY_GRID)
    )
    if r.get("grid") == screen.gpu.GRID_VERSION and fresh["paths"] != r["paths"]:
        raise ValueError("Refit changed")
    for key in ("params", "passed", "recovered", "cpu"):
        if fresh[key] != r[key]:
            raise ValueError("Changed " + key)
    if "vetting" in meta and fresh.get("vetting") != r.get("vetting"):
        raise ValueError("Changed vetting")
    print("Reproduced", k, r["kind"], r["passed"], r["recovered"])


if __name__ == "__main__":
    c = connect()
    if len(sys.argv) > 1:
        replay(c, sys.argv[1])
    else:
        main(c)
