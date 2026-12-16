"""One additional visit per object. No frequency search on the test sector."""

import argparse
import gzip
import re
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from collect import load, prior, require, sha, write


def native(path, sector, tic):
    h = sha(path.read_bytes())
    # Verify identity, time scale and the raw FITS checksums before using native cadence.
    prior.exposure(path, sector, tic, h)
    with fits.open(path) as hdus:
        a = hdus[1].data
        t = a["TIME"].astype(float)
        y = a["PDCSAP_FLUX"].astype(float)
        good = (a["QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
    require(good.sum() > 1000, "missing cadence coverage")
    return t[good], (y[good] / np.median(y[good]) - 1) * 1e6, h


def centered(a):
    return a - np.mean(a, axis=0)


def features(t, clock):
    p, h, w = clock
    phase = (t - h) / p
    n = np.rint(phase)
    offset = (phase - n) * p / w
    dip = np.clip((0.5 - abs(offset)) / 0.18, 0, 1)
    even = n % 2 == 0
    x = {
        "dip": centered(-dip[:, None]),
        "alternate": centered(-dip[:, None] * np.column_stack([even, ~even])),
    }
    for rate in [0.5, *range(1, 13)]:
        a = phase * (2 * np.pi * rate)
        x[str(rate)] = centered(np.column_stack([np.sin(a), np.cos(a)]))
    return x


def times(r, old):
    for i, name in enumerate(r["names"]):
        folder = "blind" if i < 2 else "continuation"
        yield native(
            old / folder / "fits" / name.replace("_tp.", "_lc."),
            r["sector"] + i,
            r["tic"],
        )


def predict(r, old):
    train = list(times(r, old))
    x = [features(t, r["clock"]) for t, y, h in train]
    y = np.concatenate([centered(y) for _, y, _ in train])
    fit, err = {}, {}
    for key in x[0]:
        design = np.vstack([part[key] for part in x])
        coef = np.linalg.lstsq(design, y, rcond=None)[0]
        fit[key] = coef.tolist()
        err[key] = np.mean((y - design @ coef) ** 2)
    best = min((k for k in err if k not in ["dip", "alternate"]), key=err.get)
    return {
        "inputs": [h for _, _, h in train],
        "wave": best,
        "coefficients": {k: fit[k] for k in ("dip", "alternate", best)},
    }


def later(index, targets):
    selected = {}
    for path in sorted(index.glob("*.txt.gz"), key=lambda p: int(p.name.split(".")[0])):
        s = int(path.name.split(".")[0])
        data = gzip.decompress(path.read_bytes()).decode()
        for r in targets:
            code = r["code"]
            if s <= r["sector"] + 2 or code in selected:
                continue
            k = f"{r['tic']:016d}"
            a = re.findall(
                rf"-o (tess[0-9]{{13}}-s{s:04d}-{k}-[0-9]{{4}}-s_lc\.fits) ", data
            )
            if a:
                [name] = a
                selected[code] = [s, k, name]
    return selected


def score(r, forecast, path):
    s, k, _ = forecast["next"]
    t, y, h = native(path, s, k)
    x = features(t, r["clock"])
    y = centered(y)
    skill = {}
    for key, c in forecast["coefficients"].items():
        prediction = x[key] @ np.asarray(c)
        skill[key if key in ("dip", "alternate") else "wave"] = round(
            float(np.mean(y**2 - (y - prediction) ** 2)), 2
        )
    p, epoch, w = r["clock"]
    phase = (t - epoch) / p
    n = np.rint(phase)
    z = (phase - n) * p / w
    depths = []
    for i in np.unique(n):
        q = n == i
        v = [
            y[q & m]
            for m in (abs(z) < 0.35, (z < -0.65) & (z > -1.25), (z > 0.65) & (z < 1.25))
        ]
        if min(map(len, v)) >= 5:
            a, b, c = map(np.median, v)
            depths.append((b + c) / 2 - a)
    return {
        "wave_rate": float(forecast["wave"]),
        "skill": skill,
        "windows": len(depths),
        "positive": int(sum(d > 0 for d in depths)),
        "median_ppm": round(float(np.median(depths))) if depths else None,
    }, h


def seal(root, study):
    files = ["Aliases.md", "collect.py", "fourth.py"]
    return {
        "production_eligible": False,
        "forecast": prior.digest(study),
        "targets": sha((root / "targets.json").read_bytes()),
        "code": {k: sha((HERE / k).read_bytes()) for k in files},
    }


def run(root, old, index, mode):
    require(
        not root.resolve().is_relative_to(HERE.parents[2]), "private directory only"
    )
    targets = load(root / "targets.json")
    path = root / "forecasts.json"
    if mode == "seal":
        picks = later(index, targets)
        study = {
            r["code"]: dict(predict(r, old), next=picks.get(r["code"])) for r in targets
        }
        require(not (root / "fits").exists(), "already acquired")
        write(path, study)
        write(HERE / "fourth-seal.json", seal(root, study))
        print(len(study), len(picks))
        return
    study = load(path)
    require(seal(root, study) == load(HERE / "fourth-seal.json"), "forecast drift")
    out, receipt = {}, {}
    (root / "fits").mkdir(exist_ok=True)
    for r in targets:
        code = r["code"]
        f = study[code]
        out[code] = None
        if f["next"] is None:
            continue
        if mode == "fetch" and not prior.retrieve((root, f["next"])):
            continue
        src = root / "fits" / f["next"][2]
        if not src.exists():
            continue
        out[code], receipt[code] = score(r, f, src)
    doc = {
        "visits": out,
        "receipts": prior.digest(receipt),
        "production_eligible": False,
    }
    write(root / "fourth-receipts.json", receipt)
    if mode == "fetch":
        write(HERE / "fourth.json", doc)
    else:
        require(doc == load(HERE / "fourth.json"), "different measurements")
    print(len(receipt), "later light curves")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["seal", "fetch", "verify"])
    p.add_argument("root", type=Path)
    p.add_argument("--old", type=Path)
    p.add_argument("--index", type=Path)
    a = p.parse_args()
    run(a.root, a.old, a.index, a.mode)
