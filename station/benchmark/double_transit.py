"""A one-use injection diagnostic. No promotion or external actions.

Use all 48 previously unexposed comparison hosts. Compare the independent
harmonic search with a period-matched, six-peak Astropy search at 500 ppm.
No archived peaks or signal labels enter either search. Record how often
both periods are present, plus first-signal vetoes on unchanged photometry.
"""

import argparse
import io
import json
import secrets
import sys
import tempfile
import zipfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from transit_modes import host

import research
from research import digest


def protocol(plan):
    return dict(
        plan=digest(plan.read_bytes()),
        sources=research.sources(),
        panel=digest((research.HOME.parent / "panel.py").read_bytes()),
        exercise=digest(Path(__file__).read_bytes()),
        kit=research.KIT_SHA,
    )


def seal(plan, folder):
    hosts = json.loads(plan.read_bytes())
    if hosts["exposure_now"] or len(set(hosts["ids"])) != 48 or len(hosts["ids"]) != 48:
        raise ValueError("Wrong challenge population")
    folder.mkdir(exist_ok=False)
    seed = secrets.token_bytes(32)
    (folder / "seed").write_bytes(seed)
    lock = dict(protocol(plan), commitment=digest(seed))
    raw = json.dumps(lock, sort_keys=True).encode()
    (folder / "lock.json").write_bytes(raw)
    print(digest(raw))


def lightcurve(star, cache):
    import replay

    sys.path.append(str(research.HOME.parent))
    import panel

    files = []
    for group in (9, 12):
        found = 0
        for q in range(group, group + 3):
            key = star.zfill(9)
            date = panel.DATES[q - 9]
            name = f"kplr{key}-{date}_llc.fits"
            path = cache / name
            receipt = cache / (name + ".404")
            if receipt.is_file():
                if path.exists() or receipt.read_bytes() != b"404":
                    raise ValueError("Conflicting receipt")
                continue
            url = f"https://archive.stsci.edu/missions/kepler/lightcurves/{key[:4]}/{key}/{name}"
            raw = path.read_bytes()
            panel.validate_quarter(raw, star, q)
            files.append(dict(quarter=q, url=url, sha256=digest(raw)))
            found += 1
            if found == 2:
                break
        if found < 2:
            return dict(excluded="missing quarters")
    try:
        data = replay.run.read(dict(kepid=star, files=files), cache, True)
    except ValueError as exc:
        if str(exc) != "Insufficient coverage or unordered data":
            raise
        return dict(excluded="coverage", files=files)
    return dict(data=data, files=files)


def inject(data, rng, period, ratio, density):
    import batman

    params = batman.TransitParams()
    params.per = period
    params.t0 = data[0, 0] + rng.random() * period
    params.rp = ratio
    params.a = 4.2083 * (density * period**2) ** (1 / 3)
    params.inc = np.degrees(np.arccos(rng.uniform(0, 0.90) / params.a))
    params.ecc, params.w = 0.0, 90.0
    params.limb_dark, params.u = "quadratic", [0.40, 0.22]
    value = batman.TransitModel(
        params, data[0], exp_time=0.0204336, supersample_factor=11
    ).light_curve(params)
    result = data.copy()
    result[1] *= value
    result[3] = result[1]
    return result


def reference(early):
    if np.any(early[4] > 11):
        raise ValueError("Late sample")
    bls = BoxLeastSquares(*early[:3])
    grid = np.geomspace(1.2, 7.0, 28000)
    scan = bls.power(grid, [0.06, 0.10, 0.14, 0.18], oversample=5)
    power = scan.power.copy()
    peaks = []
    for _ in range(6):
        j = power.argmax()
        p = grid[j]
        local = bls.power(
            p * np.linspace(0.9998, 1.0002, 101), [scan.duration[j]], oversample=15
        )
        peaks.append(float(local.period[local.power.argmax()]))
        power[abs(grid / p - 1) < 0.0012] = -np.inf
    return peaks


def measure(job):
    k, cache, seed = job
    doc = lightcurve(k, cache)
    if "excluded" in doc:
        return dict(kepid=k, **doc)
    data = doc.pop("data")
    hdr = fits.getheader(cache / doc["files"][0]["url"].split("/")[-1])
    star = host(hdr.get("RADIUS") or 0, hdr.get("LOGG") or 0)
    rng = np.random.default_rng(seed)
    density = np.exp(rng.uniform(np.log(0.4), np.log(2.0)))
    first = float(rng.uniform(1.35, 3.5))
    second = float(rng.uniform(1.45 * first, 6.8))
    double = inject(data, rng, first, rng.uniform(0.03, 0.06), density)
    double = inject(double, rng, second, rng.uniform(0.012, 0.03), density)
    baseline = reference(double[:, double[4] <= 11])
    # No injection parameters, host ID or generation seed are search inputs.
    trial = research.predict(double, star, (), 1729)
    unmodified = research.predict(data, star, (), 1729)
    return dict(
        kepid=k,
        files=doc["files"],
        truth=[first, second],
        baseline=baseline,
        search=trial,
        original=unmodified,
    )


def summarize(rows):
    groups = {"reference": Counter(), "trial": Counter()}
    paired = Counter(gain=0, loss=0)
    count, passed = 0, 0
    for doc in rows:
        if "excluded" in doc:
            continue
        count += 1
        fit = doc["original"]["fit"]
        passed += bool(fit and not fit["flags"])
        hits = []
        for key, periods in (
            ("reference", doc["baseline"]),
            ("trial", [m["period"] for m in doc["search"]["modes"]]),
        ):
            inside = [
                any(abs(p / q - 1) < 0.0005 for p in periods) for q in doc["truth"]
            ]
            groups[key].update(
                dict(first=int(inside[0]), second=int(inside[1]), both=int(all(inside)))
            )
            hits.append(all(inside))
        paired["gain"] += hits[1] and not hits[0]
        paired["loss"] += hits[0] and not hits[1]
    return dict(
        hosts=count,
        excluded=len(rows) - count,
        unmodified_passes=passed,
        groups=groups,
        paired=paired,
    )


def execute(plan, folder, lock_digest, archive, cache, workers):
    raw = (folder / "lock.json").read_bytes()
    seed = (folder / "seed").read_bytes()
    if (
        digest(raw) != lock_digest
        or json.loads(raw) != dict(protocol(plan), commitment=digest(seed))
        or (folder / "result.json").exists()
    ):
        raise ValueError("Invalid or spent challenge")
    ids = json.loads(plan.read_bytes())["ids"]
    kit = archive.read_bytes()
    if digest(kit) != research.KIT_SHA:
        raise ValueError("Unexpected kit")
    with tempfile.TemporaryDirectory() as tmp:
        with zipfile.ZipFile(io.BytesIO(kit)) as z:
            z.extractall(tmp)
        with ProcessPoolExecutor(
            workers, initializer=research.init, initargs=(Path(tmp) / "forbit-replay",)
        ) as pool:
            rows = list(
                pool.map(
                    measure,
                    [(k, cache, int(digest(seed + k.encode()), 16)) for k in ids],
                )
            )
    if [row["kepid"] for row in rows] != ids or json.loads(raw) != dict(
        protocol(plan), commitment=digest(seed)
    ):
        raise ValueError("Incomplete or changed injection study")
    result = dict(lock=lock_digest, seed=seed.hex(), rows=rows, summary=summarize(rows))
    with (folder / "result.json").open("x") as f:
        json.dump(result, f, allow_nan=False, sort_keys=True)
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan", type=Path, required=True)
    p.add_argument("--folder", type=Path, required=True)
    p.add_argument("--lock")
    p.add_argument("--cache", type=Path)
    p.add_argument("--kit", type=Path)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    if args.lock:
        execute(args.plan, args.folder, args.lock, args.kit, args.cache, args.workers)
    else:
        seal(args.plan, args.folder)
