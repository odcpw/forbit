"""Operator side only. Three alternative causes, all without an extra long-period source."""

import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "competing"), str(HERE.parent / "joint17")]
from enroll import key, sha
from package import build, inject

CHALLENGES = ("alternating", "overlap", "wave")


def simulate(t, index, seed, k, arm):
    """One independent randomization per host and intervention. Return PSF loss."""
    rng = np.random.default_rng(int(key(seed, f"alternative/{arm}/{k}"), 16))
    u = rng.uniform
    p = u(61, 100)
    h = u(0, p)
    d = u(0.085, 0.14)
    depth = np.exp(u(np.log(0.002), np.log(0.016)))
    varying = (index // 4) % 2

    def train(step, epoch, width):
        geometry = (u(0.25, 0.3), u(0, 0.60), u(0.20, 0.50), u(0.05, 0.25))
        timing = (varying * width * u(0, 0.08), u(200, 900), u(0, 2 * np.pi))
        return inject.render(t, step, epoch, width, geometry, timing)

    if arm == "alternating":
        n = 2 * int(rng.integers(2, 33))
        step = p / n
        pulse, _ = train(step, h, d)
        parity = np.rint((t - h) / step).astype(np.int64) % 2
        signal = pulse * np.where(parity == 0, 1.0, u(0.40, 0.90))
        return depth * signal, {"first": 2 * step}

    n = int(rng.integers(5, 65))
    step = p / n
    pulse, a = train(step, h, d)
    if arm == "overlap":
        # Coprime counts isolate a common eclipse every p days, plus a
        # small detuning so the two trains slide past each other.
        m = int(rng.choice([i for i in range(5, 81) if math.gcd(i, n) == 1]))
        other = p / m * (1 + u(-0.20, 0.20) * d / 1500.0)
        second, b = train(other, h + u(-0.10, 0.10) * d, d * u(0.85, 1.15))
        ratio = u(0.35, 1.0)
        if depth * (1 / a + ratio / b) > 1:
            raise ValueError("unphysical dilution")
        return depth * (pulse + ratio * second), {"first": step, "second": other}
    if arm != "wave":
        raise ValueError("unknown alternative")
    # Keep the tone off the short train's exact harmonics. The selected
    # long phases repeatedly fall near one trough, even with slight drift.
    cycles = round(p / u(2 * d, 4 * d))
    cycles += int(cycles % n == 0)
    freq = cycles / p + u(-0.08, 0.08) / 1500
    tone = np.cos(2 * np.pi * freq * (t - h) + u(-0.35, 0.35))
    return depth * (pulse + u(0.18, 0.6) * tone * np.sinc(freq * inject.CADENCE)), {
        "first": step
    }


def build_all(job):
    index, k, seed, work, _ = job
    answer, tasks = build(job)
    packet = work / "packet"
    original = answer["tokens"]["untouched"]
    t, obs = np.empty(0), None
    if tasks[original] is not None:
        with np.load(packet / (original + ".npz"), allow_pickle=False) as a:
            obs = {name: a[name] for name in a.files}
        t = obs["t"]
    extra = {}
    for arm in CHALLENGES:
        token = key(seed, f"token/{arm}/{k}")
        sig, label = simulate(t, index, seed, k, arm)
        extra[token] = {"group": f"{arm}/{index}", **label}
        tasks[token] = None
        if obs is not None:
            path = packet / (token + ".npz")
            with path.open("xb") as f:
                np.savez(
                    f,
                    t=t,
                    y=obs["y"] * (1 - sig),
                    e=obs["e"],
                    sap=obs["sap"] * (1 - sig),
                    q=obs["q"],
                )
            tasks[token] = sha(path)
    return answer, tasks, extra
