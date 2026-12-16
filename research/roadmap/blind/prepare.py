"""Isolated operator side. Build anonymous 2-minute tasks without providing any labels."""

import argparse
import hashlib
import hmac
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
from enroll import HERE, digest, load, require, write


def sources():
    deps = [
        "references.py",
        "enroll.py",
        "prepare.py",
        "clocks.py",
        "ambiguity.py",
        "forecast.py",
        "score.py",
        "Protocol.md",
        "Theory.md",
    ]
    return {name: digest(HERE / name) for name in deps} | {
        "spoc.py": digest(HERE.parents[1] / "round-eight/transfer/spoc.py")
    }


def commitment(w):
    return dict(
        plan=digest(w / "plan.json"),
        labels=digest(w / "labels.json"),
        seed=digest(w / "draw.bin"),
        sources=sources(),
        counts=load(w / "plan.json")["counts"],
    )


def read_curve(w, row, receipt):
    _, _, sector, tic, name = row
    if receipt is None:
        return None
    path = w / "fits" / name
    require(digest(path) == receipt, "changed photometry")
    with fits.open(path, memmap=False) as hdus:
        h, tab = hdus[0].header, hdus[1].data
        require(h["SECTOR"] == sector and h["TICID"] == int(tic), "identity")
        t, y = tab["TIME"].astype(float), tab["PDCSAP_FLUX"].astype(float)
        valid = (tab["QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
        t, y = t[valid], y[valid]
        if len(t) < 7200:
            return None
        require(
            np.all(np.diff(t) > 0) and abs(np.median(np.diff(t)) * 720 - 1) < 0.01,
            "cadence",
        )
        return t - t[0], y


def inject(t, rng):
    # Average a trapezoid at five points per exposure, with variable ingress.
    p = float(np.exp(rng.uniform(np.log(0.8), np.log(9.5))))
    h = rng.uniform(0, p)
    w = min(0.14 * p, 0.06 * p ** (1 / 3) * rng.uniform(0.7, 1.5))
    depth = np.exp(rng.uniform(np.log(0.0004), np.log(0.016)))
    ramp = rng.uniform(0.12, 0.38) * w
    phase = rng.choice([0.5, 0.5, 0.5, 0.42, 0.57])
    ratio = rng.choice([0.15, 0.4, 0.8, 1.0])

    def dip(center):
        time = t[:, None] + np.arange(-2, 3) / (720 * 5)
        d = abs((time - center + p / 2) % p - p / 2)
        return depth * np.clip((w / 2 - d) / ramp, 0, 1).mean(axis=1)

    return p, dip(h), ratio * dip(h + p * phase)


def prepare(w):
    lock = load(HERE / "lock.json")
    require(lock == commitment(w), "changed protocol or input")
    rows, receipts = load(w / "plan.json")["rows"], load(w / "receipts.json")
    seed = (w / "draw.bin").read_bytes()
    require(len(seed) == 32, "seed length")

    def key(s):
        return hmac.new(seed, s.encode(), hashlib.sha256).hexdigest()

    output = w / "packet"
    output.mkdir(exist_ok=True)
    tasks, answer = {}, []
    for row, receipt in zip(rows, receipts, strict=True):
        host, control, sector, _, _ = row
        curve = read_curve(w, row, receipt)
        tags = ["base", "single", "double"] if control else ["observed"]
        period = None
        if curve is not None:
            t, flux = curve
            if control:
                period, first, second = inject(
                    t, np.random.default_rng(int(key("draw/" + host), 16))
                )
                series = [flux, flux * (1 - first), flux * (1 - first - second)]
            else:
                series = [flux]
        ids = []
        for i, tag in enumerate(tags):
            token = key(tag + "/" + host)
            ids.append(token)
            require(token not in tasks, "repeated token")
            tasks[token] = None
            if curve is not None:
                file = output / (token + ".npy")
                data = np.stack([t, series[i]])
                if not file.exists():
                    np.save(file, data, allow_pickle=False)
                require(
                    np.array_equal(np.load(file, allow_pickle=False), data),
                    "different task",
                )
                tasks[token] = digest(file)
        answer.append([host, sector, period, ids])
    write(w / "answers.json", answer)
    write(output / "tasks.json", tasks)
    return dict(
        lock=digest(HERE / "lock.json"),
        tasks=digest(output / "tasks.json"),
        answers=digest(w / "answers.json"),
        receipts=digest(w / "receipts.json"),
        missing_files=receipts.count(None),
        submitted=len(tasks),
        unavailable=sum(v is None for v in tasks.values()),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("work", type=Path)
    p.add_argument("--lock", action="store_true")
    a = p.parse_args()
    if a.lock:
        require(not (a.work / "fits").exists(), "photometry already present")
        write(HERE / "lock.json", commitment(a.work))
    else:
        record = prepare(a.work)
        write(a.work / "packet" / "receipt.json", record)
        print(record)
