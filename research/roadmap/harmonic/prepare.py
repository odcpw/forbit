"""Private operator: freeze, acquire KBONUS backgrounds, package, then reveal."""

import argparse
import hashlib
import hmac
import io
import secrets
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
from score import ARMS, BANDS, HERE, check, digest, read, write

LIMIT = 5_100_480
CADENCE = 0.0204336


def stage(w):
    if (w / "cache").exists() or (w / "packet").exists():
        raise ValueError("require untouched cache")
    pool = read(w / "pool.json")
    if len(set(pool)) != len(pool) or len(pool) < 128:
        raise ValueError("pool")
    seed = secrets.token_bytes(32)
    with (w / "secret").open("xb") as f:
        f.write(seed)
    chosen = sorted(pool, key=lambda k: key(seed, "sample/" + k))[:128]
    write(w / "selection.json", chosen)
    write(
        HERE / "lock.json",
        dict(
            sources={
                n: digest(HERE / n)
                for n in ["prepare.py", "score.py", "diagnostic.py", "Protocol.md"]
            },
            pool=digest(w / "pool.json"),
            seed=digest(w / "secret"),
            selection=digest(w / "selection.json"),
        ),
    )


def key(seed, s):
    return hmac.new(seed, s.encode(), hashlib.sha256).hexdigest()


def observed(path, k):
    with fits.open(io.BytesIO(path.read_bytes()), memmap=False) as hd:
        info = hd[1].fileinfo()
        if (
            hd[0].header["KEPLERID"] != int(k)
            or hd[0].header["HLSPID"] != "KBONUS-BKG"
            or hd[1].name != "LIGHTCURVE_STITCHED"
            or info["datLoc"] + info["datSpan"] > path.stat().st_size
            or any(h.verify_checksum() != 1 for h in hd[:2])
            or hd[1].verify_datasum() != 1
        ):
            raise ValueError("archive mismatch")
        data = hd[1].data
        t = data["TIME"].astype(float)
        y = data["PSF_FLAT_FLUX"].astype(float)
        q = data["QUARTER"].astype(int)
        ok = (
            (data["SAP_QUALITY"] == 0)
            & (data["FLATTEN_MASK"] == 0)
            & np.isfinite(t + y)
            & (y > 0)
        )
        t, y, q = t[ok], y[ok], q[ok]
    if (
        len(t) < 10000
        or min(sum(q <= 11), sum(q > 11)) < 3000
        or np.any(np.diff(t) <= 0)
    ):
        return None
    for j in np.unique(q):
        y[q == j] /= np.median(y[q == j])
    return t - t[0], y, q.astype(np.int16)


def download(path, k):
    z = f"{int(k):09d}"
    url = (
        f"https://archive.stsci.edu/hlsps/kbonus-bkg/lcs/{z[:4]}/{z}/"
        f"hlsp_kbonus-bkg_kepler_kepler_kic-{z}_kepler_v1.0_lc.fits"
    )
    req = Request(
        url,
        headers={
            "Range": f"bytes=0-{LIMIT - 1}",
            "User-Agent": "fOrbit/Kepler-alias-audit",
        },
    )
    for i in range(3):
        try:
            with urlopen(req, timeout=45) as res:
                if res.status == 206 and not res.headers["Content-Range"].startswith(
                    "bytes 0-"
                ):
                    raise ValueError("range")
                raw = res.read(LIMIT)
            temp = path.with_suffix(".part")
            temp.write_bytes(raw)
            curve = observed(temp, k)
            temp.replace(path)
            return curve
        except (ValueError, OSError, IndexError, KeyError) as error:
            if i == 2:
                print("Unavailable", type(error).__name__, flush=True)
                return None
            time.sleep(2 + i)


def generate(job):
    w, i, k, seed = job
    path = w / "cache" / (k + ".fits")
    curve = observed(path, k) if path.exists() else download(path, k)
    rng = np.random.default_rng(int(key(seed, "draw/" + k), 16))
    lo, hi = BANDS[i % 4]
    n = int(rng.integers(lo, hi + 1))
    p = rng.uniform(61, 100)
    h = rng.uniform(0, p)
    width = rng.uniform(0.085, 0.14)
    depth = np.exp(rng.uniform(np.log(0.002), np.log(0.016)))
    ramp = width * rng.uniform(0.12, 0.35)
    clock = np.asarray([p, h, width])
    if curve is not None:
        t, y, q = curve

        def dip(period, epoch):
            dt = t[:, None] + np.arange(-2, 3) * CADENCE / 5
            d = abs((dt - epoch + period / 2) % period - period / 2)
            return depth * np.clip((width / 2 - d) / ramp, 0, 1).mean(axis=1)

        a = dip(p, h)
        b = dip(p / n, h)
        signals = [0, a, b, b + 0.5 * a, b + 0.1 * a, a + dip(p / n, h + 0.31 * p / n)]
    tokens = {}
    for j, arm in enumerate(ARMS):
        token = key(seed, arm + "/" + k)
        sha = None
        if curve is not None:
            target = w / "packet" / (token + ".npz")
            np.savez_compressed(
                target,
                time=t,
                depth=((1 - y * (1 - signals[j])) * 1e6).astype(np.float32),
                quarter=q,
                clock=clock,
            )
            sha = digest(target)
        tokens[token] = sha
    return [n, list(tokens), digest(path) if path.exists() else None], tokens


def prepare(w):
    seal = check()
    if any(
        digest(w / p) != seal[j]
        for p, j in (
            ("pool.json", "pool"),
            ("secret", "seed"),
            ("selection.json", "selection"),
        )
    ):
        raise ValueError("roster changed")
    folder = w / "packet"
    if (folder / "receipt.json").exists() or (w / "answers.json").exists():
        raise ValueError("closed enrollment")
    folder.mkdir(exist_ok=True)
    (w / "cache").mkdir(exist_ok=True)
    seed = (w / "secret").read_bytes()
    tasks, answers = {}, []
    with ThreadPoolExecutor(3) as pool:
        jobs = ((w, i, k, seed) for i, k in enumerate(read(w / "selection.json")))
        for row, tokens in pool.map(generate, jobs):
            tasks.update(tokens)
            answers.append(row)
            if len(answers) % 16 == 0:
                print("Processed", len(answers), flush=True)
    write(w / "answers.json", answers)
    write(folder / "tasks.json", tasks)
    receipt = dict(
        lock=digest(HERE / "lock.json"),
        tasks=digest(folder / "tasks.json"),
        answers=digest(w / "answers.json"),
        missing=sum(v is None for v in tasks.values()),
    )
    write(folder / "receipt.json", receipt)
    print(receipt)


def reveal(w):
    check()
    folder = w / "packet"
    seal = read(HERE / "seal.json")
    receipt = read(folder / "receipt.json")
    if not (
        seal["receipt"] == digest(folder / "receipt.json")
        and seal["predictions"] == digest(w / "predictions.json")
        and receipt["lock"] == digest(HERE / "lock.json")
        and receipt["answers"] == digest(w / "answers.json")
        and receipt["tasks"] == digest(folder / "tasks.json")
    ):
        raise ValueError("sealed record changed")
    votes = read(w / "predictions.json")
    if votes.keys() != read(folder / "tasks.json").keys():
        raise ValueError("missing task")
    rows = []
    for n, tokens, _ in read(w / "answers.json"):
        rows.append(
            dict(
                n=n, **{arm: votes.pop(t) for arm, t in zip(ARMS, tokens, strict=True)}
            )
        )
    if votes:
        raise ValueError("extra tasks")
    write(HERE / "votes.json", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("mode", choices=["lock", "prepare", "reveal"])
    args = p.parse_args()
    dict(lock=stage, prepare=prepare, reveal=reveal)[args.mode](args.folder)
