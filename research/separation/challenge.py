"""Blinded pixel experiment. No station inputs or writes to the live archive."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import json
import math
import os
from pathlib import Path
import secrets
import sys

import numpy as np
from scipy.signal import lfilter
from scipy.special import ndtr
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
# The previous experiment provides independent RNG streams and the integrated dip.
spec = importlib.util.spec_from_file_location(
    "joint_trial", HERE.parent / "joint/challenge.py"
)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
require = base.require

N = 1536
ARMS = ("aperture", "temporal", "separated")
DT = 1 / 48
EDGES = np.arange(8) - 0.5


def draw(seed, i):
    token = base.key(seed, i, "separation-1")
    rng = base.rng(token, i, "design")

    def logdraw(low, high):
        return math.exp(rng.uniform(math.log(low), math.log(high)))

    period = logdraw(1.4, 7)
    width = period ** (1 / 3) * rng.uniform(0.073, 0.13)
    separation = rng.uniform(0.5, 2.7)
    strength = logdraw(5, 12) if rng.random() < 0.5 else logdraw(12, 45)
    kind = str(rng.choice(["target", "neighbor", "null"], p=[0.5, 0.25, 0.25]))
    contaminant = str(rng.choice(["binary", "smooth", "quiet"], p=[0.4, 0.4, 0.2]))
    near = contaminant != "quiet" and rng.random() < 0.25
    q = (
        period / rng.integers(1, 7) * rng.uniform(0.98, 1.02)
        if near
        else logdraw(0.32, 4)
    )
    label = dict(
        kind=kind,
        period=period,
        width=width,
        epoch=rng.uniform(0, period),
        faint=strength < 12,
        contaminant=contaminant,
        separation=separation,
        near=near,
    )
    props = dict(
        strength=strength,
        other_period=q,
        flux=logdraw(6e4, 2e6),
        ratio=logdraw(0.2, 3),
        sky=logdraw(1e3, 8e3),
    )
    return base.key(token, i, "name").hex()[:32], label, props, token


def motion(r, n, scale):
    # Exponential correlation for the smooth component of pointing and variability.
    rho = math.exp(-DT / r.uniform(0.08, 0.75))
    raw = r.normal(size=n)
    raw[1:] *= math.sqrt(1 - rho * rho)
    return scale * lfilter([1.0], [1.0, -rho], raw)


def response(center, sigma):
    # Gaussian mass between pixel boundaries. Do not renormalize edge losses.
    fractions = np.diff(ndtr((EDGES - center[..., None]) / sigma[:, None]), axis=-1)
    return fractions[:, 1, :, None] * fractions[:, 0, None, :]


def light(r, t, label, a):
    # Equal *absolute* transit loss on the two possible hosts. For a dim
    # neighbor the same loss therefore requires a deeper fractional eclipse.
    p, w = label["period"], label["width"]
    noise = math.sqrt(a["flux"] + 9 * (a["sky"] + 30**2))
    amplitude = min(
        0.045 * a["flux"], a["strength"] * noise / math.sqrt(len(t) * w / p)
    )
    signal = amplitude * base.eclipse(t, p, label["epoch"], w, r.uniform(0.09, 0.4), DT)
    primary = a["flux"] * (1 + motion(r, len(t), r.uniform(0.0001, 0.00065)))
    second = np.ones_like(t)
    q = a["other_period"]
    epoch = r.uniform(0, q)
    if label["contaminant"] == "binary":
        duration = r.uniform(0.06, 0.15) * q
        depth = r.uniform(0.045, 0.32)
        second -= depth * base.eclipse(t, q, epoch, duration, 0.25, DT)
        second -= (
            depth
            * r.uniform(0.2, 0.95)
            * base.eclipse(t, q, epoch + r.uniform(0.43, 0.57) * q, duration, 0.32, DT)
        )
    elif label["contaminant"] == "smooth":
        phase = 2 * np.pi * (t - epoch) / q
        shape = np.cos(phase) + 0.35 * np.cos(2 * phase + r.uniform(0, 2 * np.pi))
        second += r.uniform(0.008, 0.105) * shape * (1 + 0.12 * np.sin(0.32 * t))
    second *= a["ratio"] * a["flux"]
    if label["kind"] == "target":
        primary -= signal
    if label["kind"] == "neighbor":
        second -= signal
    return primary, second


def observation(seed, i):
    name, label, a, token = draw(seed, i)
    r = base.rng(token, i, "image")
    grid = np.arange(27 * 48) * DT + DT / 2
    keep = (abs(grid - r.uniform(12, 15)) > r.uniform(0.35, 0.95)) & (
        r.random(len(grid)) > 0.06
    )
    t = grid[keep]
    n = len(t)
    fluxes = light(base.rng(token, i, "sources"), t, label, a)
    angle = r.uniform(0, 2 * np.pi)
    origin = r.uniform(2.6, 3.4, 2)
    xy = np.array(
        [
            origin,
            origin + label["separation"] * np.array([math.cos(angle), math.sin(angle)]),
        ]
    )
    true_xy = xy + r.normal(0, 0.012, 2) + r.normal(0, 0.006, (2, 2))
    jitter = np.column_stack([motion(r, n, r.uniform(0.01, 0.04)) for _ in range(2)])
    jitter += r.normal(0, 0.004, jitter.shape)
    offsets = jitter + r.normal(0, 0.001, jitter.shape)
    sigma = r.uniform(0.62, 0.83, 2)
    fraction = r.uniform(0.06, 0.19)
    wing = r.uniform(1.35, 1.9)
    skew = r.uniform(-0.25, 0.25, 2)
    sky = a["sky"] * (1 + motion(r, n, 0.022))
    y, x = np.mgrid[-3:4, -3:4]
    image = sky[:, None, None] * (
        1 + r.uniform(-0.01, 0.01) * x + r.uniform(-0.01, 0.01) * y
    )
    for position, flux in zip(true_xy, fluxes, strict=True):
        center = position + jitter
        widths = sigma * r.uniform(0.98, 1.02, 2)
        prf = (1 - fraction) * response(center, widths) + fraction * response(
            center + skew, widths * wing
        )
        image += flux[:, None, None] * prf
    cube = r.poisson(image) + r.normal(0, 30, image.shape)
    # A noise estimate from the observation cannot reveal the pre-noise scene.
    error = np.sqrt(np.maximum(cube, 0) + 30**2)
    return name, (t, cube, error, xy, offsets, label["period"], label["width"])


def check(results, period):
    require(isinstance(results, dict) and set(results) == set(ARMS), "wrong experiment")
    for value in results.values():
        require(
            value is None or (base.finite(value) and 0 <= value < period),
            "invalid phase",
        )


def one(task):
    from detector import forecast

    name, inputs = observation(*task)
    decisions = {
        k: float(v) if isinstance(v, np.floating) else v
        for k, v in forecast(*inputs).items()
    }
    check(decisions, inputs[-2])
    return name, decisions


def predict(seed, workers):
    with ProcessPoolExecutor(workers) as pool:
        rows = list(pool.map(one, ((seed, i) for i in range(N)), chunksize=4))
    require(len(base.distinct(rows)) == N, "incomplete draw")
    return json.dumps(
        rows, sort_keys=True, allow_nan=False, separators=(",", ":")
    ).encode()


def outcome(label, epoch):
    if epoch is None:
        return "silent"
    if label["kind"] != "target":
        return label["kind"]
    p = label["period"]
    error = abs((epoch - label["epoch"] + p / 2) % p - p / 2)
    return "correct" if error <= label["width"] / 4 else "wrong_phase"


def report(seed, rows):
    require(len(rows) == N and len(base.distinct(rows)) == N, "incomplete decisions")
    totals = Counter()
    fields = ["correct", "wrong_phase", "neighbor", "null", "silent", "faint_correct"]
    scores = {arm: Counter(dict.fromkeys(fields, 0)) for arm in ARMS}
    gains = {arm: [] for arm in ARMS}
    for i, (name, result) in enumerate(rows):
        expected, label, _, _ = draw(seed, i)
        require(name == expected, "host order")
        check(result, label["period"])
        totals[label["kind"]] += 1
        groups = []
        if label["kind"] == "target":
            groups = [
                label["contaminant"],
                "faint" if label["faint"] else "bright",
                "close" if label["separation"] < 1.2 else "wide",
            ]
            if label["near"]:
                groups.append("near")
            totals.update({"target_" + x: 1 for x in groups})
        for arm in ARMS:
            tag = outcome(label, result[arm])
            scores[arm][tag] += 1
            gains[arm].append(tag == "correct")
            if tag == "correct":
                scores[arm].update({x + "_correct": 1 for x in groups})

    for c in scores.values():
        require(
            sum(c[k] for k in fields if k != "faint_correct") == N
            and c["faint_correct"] + c["bright_correct"] == c["correct"]
            and c["wide_correct"] + c["close_correct"] == c["correct"],
            "score mismatch",
        )

    def contrast(arm):
        challenger, base_arm = scores["separated"], scores[arm]
        delta = np.subtract(gains["separated"], gains[arm], dtype=int)
        w, l = int(sum(delta == 1)), int(sum(delta == -1))
        tail = float(binom.sf(w - 1, w + l, 0.5)) if w + l else 1.0
        gates = dict(
            paired=tail <= 0.01,
            minimum=w - l >= 24,
            faint=challenger["faint_correct"] >= base_arm["faint_correct"],
        )
        for tag in ("wrong_phase", "neighbor", "null"):
            gates[tag] = challenger[tag] <= base_arm[tag]
        return dict(
            wins=w, losses=l, net=w - l, p=tail, gates=gates, passed=all(gates.values())
        )

    contrasts = {a: contrast(a) for a in ("aperture", "temporal")}
    return dict(
        hosts=N,
        synthetic=True,
        totals=totals,
        scores=scores,
        separated_vs=contrasts,
        passed=all(c["passed"] for c in contrasts.values()),
        promoted=False,
    )


def write(path, raw, tag):
    require(len(raw) < 2**20, "forecast size")
    if path.exists():
        require(path.read_bytes() == raw, "changed data")
    else:
        with path.open("xb") as f:
            f.write(raw)
    print(base.digest(raw), tag)


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("prepare", "predict", "score", "recount"))
    p.add_argument("folder", nargs="?", type=Path)
    p.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = p.parse_args()
    replay = args.action == "recount"
    if not replay and not args.folder:
        p.error("provide a private folder")
    if args.action == "prepare":
        args.folder.mkdir(mode=0o700, exist_ok=False)
        write(args.folder / "seed", secrets.token_bytes(32), "pixels-seed")
        return
    seals = base.distinct(
        [
            (tag, h)
            for h, tag in (
                line.split()
                for line in (HERE / "seals.sha256").read_text().splitlines()
            )
        ]
    )
    seed = (
        bytes.fromhex((HERE / "retired-pixels.hex").read_text())
        if replay
        else (args.folder / "seed").read_bytes()
    )
    require(
        len(seed) == 32
        and base.digest(seed) == seals["pixels-seed"] != seals["faint-seed"],
        "wrong or repeated seed",
    )
    if args.action == "predict":
        write(
            args.folder / "forecasts.json",
            predict(seed, args.workers),
            "pixels-forecasts",
        )
        return
    for tag in ("pixels-forecasts", "faint-forecasts"):
        require(len(bytes.fromhex(seals[tag])) == 32, "missing forecast lock")
    raw = (
        predict(seed, args.workers)
        if replay
        else (args.folder / "forecasts.json").read_bytes()
    )
    require(base.digest(raw) == seals["pixels-forecasts"], "changed forecasts")
    rows = json.loads(raw, object_pairs_hook=base.distinct)
    print(json.dumps(report(seed, rows), sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
