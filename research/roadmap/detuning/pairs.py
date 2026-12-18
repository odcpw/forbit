"""Operator-only additional paired interventions, outside the 26 original gates."""

import math

import numpy as np
from challenges import CHALLENGES, build_all, inject, key, sha

PAIRS = ("drift", "drift_plus", "twins", "shoulder")
ALL = CHALLENGES + PAIRS


def simulate(t, seed, k):
    rng = np.random.default_rng(int(key(seed, "sliding/" + k), 16))
    u = rng.uniform

    def shape():
        return u(0.25, 0.30), u(0, 0.60), u(0.20, 0.50), u(0.05, 0.25)

    def pulse(step, h, d, profile):
        return inject.render(t, step, h, d, profile, (0.0, 1.0, 0.0))

    p = u(61, 100)
    h = u(0, p)
    n = int(rng.integers(16, 47))
    m = int(rng.choice([j for j in range(6, 32) if math.gcd(n, j) == 1]))
    width = min(0.47, (p / n) / u(4.3, 8.5))
    narrow = max(0.055, width * u(0.18, 0.46))
    slip = rng.choice([-1.0, 1.0]) * narrow * u(0.04, 0.26)
    step = (p - slip) / m
    # The crossing time is randomized over the middle half of the mission.
    middle = h + p * round((u(500, 1200) - h) / p)
    common, a = pulse(p / n, h, width, shape())
    rival, b = pulse(step, middle + narrow * u(-0.25, 0.25), narrow, shape())
    long, c = pulse(p, h, width * u(0.80, 1.15), shape())
    depth = np.exp(u(np.log(0.003), np.log(0.014)))
    ratio = u(0.6, 1.35)
    addition = u(0.20, 0.50)
    if depth * (1 / a + ratio / b + addition / c) > 1:
        raise ValueError("unphysical dilution")
    base = depth * (common + ratio * rival)
    label = {"p": p, "h": h, "n": n, "width": width, "first": p / n, "second": step}
    yield "drift", base, label
    yield "drift_plus", base + depth * addition * long, label

    rng = np.random.default_rng(int(key(seed, "binary/" + k), 16))
    u = rng.uniform
    p = u(61, 100)
    h = u(0, p)
    width = u(0.12, 0.22)
    depth = np.exp(u(np.log(0.003), np.log(0.014)))
    ratio = u(0.40, 0.65)
    geometry = shape()
    short, a = pulse(p / 2, h, width, geometry)
    same, b = pulse(p, h, width, geometry)
    offset = rng.choice([-1.0, 1.0]) * width * u(0.65, 0.83)
    shifted, c = pulse(p, h + offset, width * u(0.38, 0.55), shape())
    if depth * (1 / a + ratio / min(b, c)) > 1:
        raise ValueError("unphysical dilution")
    label = {"p": p, "h": h, "n": 2, "width": width, "first": p / 2}
    yield "twins", depth * (short + ratio * same), label
    yield "shoulder", depth * (short + ratio * shifted), label


def build(job):
    index, k, seed, work, _ = job
    answer, tasks, extra = build_all(job)
    packet = work / "packet"
    src = answer["tokens"]["untouched"]
    original = None
    if tasks[src] is not None:
        with np.load(packet / (src + ".npz"), allow_pickle=False) as data:
            original = {name: data[name] for name in data.files}
    t = original["t"] if original is not None else np.empty(0)
    for arm, sig, truth in simulate(t, seed, k):
        token = key(seed, f"token/{arm}/{k}")
        extra[token] = dict(truth, group=f"{arm}/{index}")
        tasks[token] = None
        if original is not None:
            path = packet / (token + ".npz")
            with path.open("xb") as stream:
                np.savez(
                    stream,
                    **dict(
                        original,
                        y=original["y"] * (1 - sig),
                        sap=original["sap"] * (1 - sig),
                    ),
                )
            tasks[token] = sha(path)
    return answer, tasks, extra
