"""Independent synthetic joint-survey challenge. See Challenge.md before use."""

import argparse
from collections import Counter
import hashlib
import hmac
import json
import math
from pathlib import Path
import secrets

import numpy as np
from scipy.signal import lfilter
from scipy.stats import binom


QUEUES, SIZE = 512, 4
ALPHA, MIN_NET = 0.025, 16


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def key(seed, i, stream):
    require(isinstance(seed, bytes) and len(seed) == 32, "use 32 private bytes")
    return hmac.digest(seed, f"paired-v1/{i}/{stream}".encode(), "sha256")


def rng(seed, i, stream):
    return np.random.default_rng(int.from_bytes(key(seed, i, stream), "big"))


def design(seed, i):
    """Draw proposals before selecting any signal. No measurement data needed to score."""
    r = rng(seed, i, "bank")
    p = math.exp(r.uniform(math.log(4), math.log(30)))
    offset = r.choice([-1, 1]) * r.uniform(0.00018, 0.00075)
    q = math.exp(r.uniform(math.log(2), math.log(60)))
    bank = r.permutation([p, p / 2, 2 * p, p * (1 + offset), q]).tolist()

    r = rng(seed, i, "source")
    kind = str(r.choice(
        ["target", "null", "blend", "binary", "artifact", "wave"],
        p=[0.45, 0.17, 0.10, 0.10, 0.10, 0.08],
    ))
    candidate = r.choice(bank)
    width = np.clip(r.uniform(.080, .155) * candidate**(1/3), .10, .35)
    period = candidate * (1 + r.uniform(-.35, .35) * width / 1400)
    sigma = math.exp(r.uniform(math.log(.00035), math.log(.002)))
    # Nominal S/N uses expected exposure count, independent of actual sampling.
    strength = math.exp(r.uniform(math.log(3), math.log(19)))
    depth = min(.035, strength * sigma / math.sqrt(4500 * width / period))
    truth = dict(kind=kind, period=float(period), width=float(width))
    params = dict(
        epoch=r.uniform(0, period), ingress=r.uniform(.09, .38),
        sigma=sigma, depth=depth, binary_ratio=r.uniform(.32, .96),
        secondary_phase=r.uniform(.43, .57), direction=r.uniform(0, 2*np.pi),
        stellar_period=math.exp(r.uniform(math.log(1.5), math.log(35))),
        stellar_phase=r.uniform(0, 2*np.pi), stellar_amp=r.uniform(0, .75),
    )
    return key(seed, i, "id").hex()[:32], bank, truth, params


def schedule(r, survey):
    """Sparse observing windows with independent gaps, interruptions and jitter."""
    if survey == "K":
        dt = 29.4 / 1440
        start = np.arange(15)*91 + r.uniform(1, 74, 15)
        spans = r.uniform(6.0, 9.0, 15)
    else:
        dt = 30 / 1440
        years = np.sort(r.choice(5, size=r.integers(1, 4), replace=False))
        start = 3400 + 365.25 * years + r.uniform(0, 27, len(years))
        spans = r.uniform(23, 27, len(years))
    times, groups = [], []
    for j, (s, span) in enumerate(zip(start, spans)):
        t = np.arange(s, s+span, dt)
        gap = r.uniform(.3, .7) * span
        keep = (np.abs(t - s - gap) > r.uniform(.10, .70)) & (
            r.random(len(t)) > r.uniform(.01, .09)
        )
        t = t[keep] + .004 * np.sin(2*np.pi*t[keep] / 365.25)
        times.append(t)
        groups.append(np.full(len(t), j, dtype=np.int32))
    return np.concatenate(times), np.concatenate(groups), dt


def eclipse(t, period, epoch, width, ingress, dt):
    def shape(x):
        d = np.abs((x - epoch + .5*period) % period - .5*period)
        return np.clip((.5*width - d) / (ingress * width), 0, 1)
    return (shape(t - dt/3) + shape(t) + shape(t + dt/3)) / 3


def instrument(r, survey, truth, a):
    t, group, dt = schedule(r, survey)
    n, m = len(t), int(group[-1]) + 1
    sigma = a["sigma"] * (1 if survey == "K" else r.uniform(.95, 2.8))
    e = sigma * r.uniform(.85, 1.2, m)[group] * r.uniform(.92, 1.08, n)
    # Independent red processes per observing window, also reset after long gaps.
    rho = math.exp(-dt / r.uniform(.05, .28))
    red = np.empty(n)
    edges = np.r_[0, 1 + np.flatnonzero(np.diff(t) > 4*dt), n]
    for i, j in zip(edges[:-1], edges[1:]):
        z = r.normal(size=j-i)
        z[1:] *= math.sqrt(1 - rho*rho)
        red[i:j] = lfilter([1.], [1., -rho], z)
    y = e*r.normal(size=n) + sigma * (
        r.uniform(.08, .42)*red + r.normal(0, .5, m)[group]
        + a["stellar_amp"] * np.sin(2*np.pi*t/a["stellar_period"] + a["stellar_phase"])
    )
    dx, dy = r.normal(size=(2, n))
    outliers = r.random(n) < .001
    y[outliers] += r.normal(0, 3*sigma, outliers.sum())
    for _ in range(r.poisson(1.5)):
        center = r.choice(t)
        y += sigma*r.uniform(-3, 3)*np.exp(-.5*((t-center)/r.uniform(.01,.09))**2)

    p, w, kind = truth["period"], truth["width"], truth["kind"]
    h = a["epoch"]
    trap = eclipse(t, p, h, w, a["ingress"], dt)
    if kind == "binary":
        trap += a["binary_ratio"] * eclipse(
            t, p, h + p*a["secondary_phase"], .85*w, .38, dt
        )
    if kind in ("target", "binary", "blend"):
        depth = a["depth"]
        if survey == "T":
            depth *= r.uniform(.25, 1.2) if kind != "blend" else r.uniform(.1, 2.5)
        y -= depth * trap
        if kind == "blend":
            motion = r.uniform(.15, 1.25) * depth * trap / e
            dx += motion * math.cos(a["direction"])
            dy += motion * math.sin(a["direction"])
    elif kind == "artifact" and survey == "K":
        y -= a["depth"] * trap
    elif kind == "wave":
        y -= .55 * a["depth"] * np.cos(2*np.pi*(t-h)/p)
    return survey, t, y, e, group, dx, dy


def hosts(seed):
    """Only pass the first three items to the detector. Never train across hosts."""
    for i in range(QUEUES * SIZE):
        name, bank, truth, a = design(seed, i)
        visits = [instrument(rng(seed, i, s), s, truth, a) for s in ("K", "T")]
        yield name, visits, bank, truth


def score(truth, period):
    return (
        truth["kind"] == "target" and period is not None
        and abs(period/truth["period"] - 1) * 1400 <= .5 * truth["width"]
    )


def distinct(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), "duplicate record")
    return result


def finite(x):
    return type(x) in (float, int) and math.isfinite(x)


def power(win=.10, loss=.05):
    d = np.arange(QUEUES+1)
    need = np.maximum(1 + binom.ppf(1-ALPHA, d, .5), (d + MIN_NET + 1)//2)
    return float(binom.pmf(d, QUEUES, win+loss) @ binom.sf(need-1, d, win/(win+loss)))


def evaluate(seed, predictions):
    require(isinstance(predictions, dict) and len(predictions) == QUEUES*SIZE, "cohort")
    methods = ("single", "joint")
    labels = ("nominations", "unused", "correct", "false_reviews", "control_reviews",
              "wrong_clock", "null", "blend", "binary", "artifact", "wave")
    counts = {k: Counter(dict.fromkeys(labels, 0)) for k in methods}
    cohorts = Counter()
    paired = Counter(dict.fromkeys(("wins", "losses", "both", "neither"), 0))
    for group in range(QUEUES):
        items = {}
        for index in range(group * SIZE, (group+1) * SIZE):
            name, _, truth, _ = design(seed, index)
            choices = predictions.pop(name)
            require(isinstance(choices, list) and len(choices) == 2, "two methods")
            for pair in choices:
                require(isinstance(pair, list) and len(pair) == 2, "invalid forecast")
                p, z = pair
                require(finite(z) and (p is None or (finite(p) and p > 0)), "invalid value")
            items[name] = truth, choices
            cohorts[truth["kind"]] += 1
        hits = []
        for j, method in enumerate(methods):
            queue = [
                (-choices[j][1], name)
                for name, (_, choices) in items.items() if choices[j][0] is not None
            ]
            c = counts[method]
            c["nominations"] += len(queue)
            if queue:
                _, name = min(queue)
                truth, choices = items[name]
                ok = score(truth, choices[j][0])
                category = "correct" if ok else (
                    "wrong_clock" if truth["kind"] == "target" else truth["kind"]
                )
                c[category] += 1
                c["false_reviews"] += int(not ok)
                c["control_reviews"] += int(truth["kind"] != "target")
            else:
                ok = False
                c["unused"] += 1
            hits.append(ok)
        paired[{(False, True): "wins", (True, False): "losses",
                (True, True): "both", (False, False): "neither"}[tuple(hits)]] += 1
    require(not predictions, "extra hosts")
    w, l = paired["wins"], paired["losses"]
    p = float(binom.sf(w-1, w+l, .5))
    single, joint = (counts[m] for m in methods)
    gates = {
        "paired": p <= ALPHA, "minimum_net": w-l >= MIN_NET,
        "false_reviews": joint["false_reviews"] <= single["false_reviews"],
        "control_reviews": joint["control_reviews"] <= single["control_reviews"],
        "wrong_clock": joint["wrong_clock"] <= single["wrong_clock"],
    }
    return dict(
        simulated=True, promoted=False, queues=QUEUES, per_queue=SIZE,
        counts=counts, cohorts=cohorts, paired=paired, net=w-l,
        exact_one_sided=p, planning_power_primary=power(), gates=gates,
        simulation_pass=all(gates.values()),
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="mode", required=True)
    prepare = sub.add_parser("prepare")
    prepare.add_argument("work", type=Path)
    judge = sub.add_parser("score")
    judge.add_argument("work", type=Path)
    judge.add_argument("predictions", type=Path)
    judge.add_argument("--sha256", required=True)
    judge.add_argument("--seed-hash", required=True)
    args = cli.parse_args()
    if args.mode == "prepare":
        args.work.mkdir(mode=0o700, parents=True, exist_ok=True)
        require(args.work.stat().st_mode & 0o077 == 0, "private directory required")
        seed = secrets.token_bytes(32)
        with (args.work / "seed").open("xb") as f:
            f.write(seed)
        print(digest(seed))
        return
    seed = (args.work / "seed").read_bytes()
    require(digest(seed) == args.seed_hash, "changed seed")
    raw = args.predictions.read_bytes()
    require(digest(raw) == args.sha256, "changed predictions")
    result = evaluate(seed, json.loads(raw, object_pairs_hook=distinct))
    result.update(seed_sha256=args.seed_hash, predictions_sha256=args.sha256)
    print(json.dumps(result, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
