"""Reuse the locked detuning interventions, including the empty-event guard."""

import argparse
import sys
from contextlib import contextmanager
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / name) for name in ("detuning", "rivals")]
import challenges
import restart
import trial
from trial import bind, settings

ALL = (*trial.pairs.ALL, "shifted")
ORIGINAL = challenges.simulate

LOCK = HERE / "lock.json"
SOURCES = (
    "../detuning/lock.json",
    "../detuning/restart.json",
    "cohort.py",
    "Enrollment.md",
    "enrollment.json",
    "references.json",
    "Protocol.md",
    "Profile.md",
    "protocol.py",
    "profile.py",
    "forecast.py",
    "replay.py",
)


def simulate(t, index, seed, k, arm):
    if arm != "shifted":
        return ORIGINAL(t, index, seed, k, arm)
    rng = np.random.default_rng(int(challenges.key(seed, "shifted/" + k), 16))
    u = rng.uniform
    p = u(61, 100)
    h = u(0, p)
    d = u(0.12, 0.22)
    shift = rng.choice([-1, 1]) * u(0.05, 0.42) * d
    amplitude = np.exp(u(np.log(0.003), np.log(0.014)))
    ratio = u(0.4, 1)

    def pulse(epoch, width):
        shape = u(0.25, 0.30), u(0, 0.60), u(0.20, 0.50), u(0.05, 0.25)
        return challenges.inject.render(t, p, epoch, width, shape, (0.0, 1.0, 0.0))

    a, x = pulse(h, d)
    b, y = pulse(h + p / 2 + shift, d * u(0.7, 1.3))
    if amplitude * (1 / x + ratio / y) > 1:
        raise ValueError("unphysical dilution")
    return amplitude * (a + ratio * b), {"first": p}


def build(job):
    with settings(
        challenges, CHALLENGES=(*challenges.CHALLENGES, "shifted"), simulate=simulate
    ):
        return trial.pairs.build(job)


@contextmanager
def scope(station=None):
    restart.verify()
    trial.check(station)
    with (
        trial.scope(station),
        settings(
            bind, HERE=HERE, LOCK=LOCK, SOURCES=SOURCES, CHALLENGES=ALL, build_all=build
        ),
        settings(trial.study.draw, HERE=HERE),
        settings(trial.study.binaries, HERE=HERE),
    ):
        yield
    trial.check(station)
    restart.verify()


def check(station=None):
    with scope(station):
        return bind.check(station)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=("freeze", "prepare"))
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    with scope():
        if args.action == "freeze":
            bind.write(LOCK, bind.intake(args.work.resolve()))
        else:
            bind.prepare(args.work.resolve())
