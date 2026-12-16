"""Independent dense prefix calculation and deterministic censoring challenges."""

import itertools
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "round-nine/forecast")]

from monitor import Monitor, p, replay
from verify import density, raw  # Round nine's dense conditional Student calculation


def dense_prefix():
    rng = np.random.default_rng(2401)
    clocks = np.array([[1.84, 0.13, 0.23], [3.27, 0.9, 0.31]])
    t = np.arange(0, 6.0, 0.137)
    u = np.r_[np.arange(6.12, 8.2, 0.122), np.arange(11.1, 13.8, 0.121)]
    banks = [p._cloud(t, x) for x in clocks]
    train, future = [p._bases(times, banks * 2) for times in (t, u)]
    y = rng.normal(0, 0.003, len(t)) - 0.011 * train[7]
    v = rng.normal(0, 0.003, len(u)) - 0.011 * future[7]
    process = Monitor(t, y, clocks, u)
    stop = process.stops[0]
    look = process.advance(u[:stop], v[:stop])
    # The one-pulse prior is uniform over the FULL schedule, even at look one.
    early = raw(t, y)
    later = raw(u[:stop], v[:stop])
    _, base = density(early, later, np.zeros((len(t), 0)), np.zeros((stop, 0)))
    ll, terms = [], {"pair": [], "once_a": [], "lost_a": []}
    for i, (period, epoch, _) in enumerate(banks[0]):
        cycles = np.rint((u - epoch) / period)
        visible = np.unique(cycles[future[i] > 0])
        for j in range(len(banks[1])):
            a = [i, j + len(banks[0])]
            x = train[a].T
            z = future[a, :stop].T.copy()
            fit, pair = density(early, later, x, z)
            ll.append(fit)
            terms["pair"].append(fit + pair)
            z[:, 0] = 0
            terms["lost_a"].append(fit + density(early, later, x, z)[1])
            lone = []
            for event in visible:
                z[:, 0] = future[i, :stop] * (cycles[:stop] == event)
                lone.append(density(early, later, x, z)[1])
            terms["once_a"].append(fit + logsumexp(lone) - np.log(len(lone)))
    err = [
        abs(look.scores[k] - (logsumexp(vv) - logsumexp(ll) - base))
        for k, vv in terms.items()
    ]
    # A prefix that reassigns prior mass to already observed cycles changes the answer.
    short = p.scores(t, y, u[:stop], v[:stop], clocks)[0]
    if abs(short["once_a"] - look.scores["once_a"]) < 0.05:
        raise ArithmeticError("example failed to distinguish moving pulse weights")
    try:
        process.advance(u[:stop], v[:stop])
    except ValueError:
        pass
    else:
        raise ValueError("accepted replayed samples")
    final = process.advance(u[stop:], v[stop:])
    truth = p.scores(t, y, u, v, clocks)[0]
    err.extend(abs(final.scores[k] - s) for k, s in truth.items())
    if not max(err) < 1e-6:
        raise ArithmeticError("conditional density mismatch")
    print(f"Maximum dense-prefix and batch-end log error {max(err):.3g}")


def scenarios():
    rng = np.random.default_rng(314)
    t = np.arange(0.0, 87.0, p.D)
    clocks = np.array([[2.72, 0.30, 0.11], [4.32, 0.85, 0.12]])

    def inject(clock):
        period, epoch, w = clock
        x = t[:, None] + p.D * ((np.arange(80) + 0.5) / 80 - 0.5)
        residual = (x - epoch + period / 2) % period - period / 2
        return np.clip((w / 2 - abs(residual)) / (0.2 * w), 0, 1).mean(1)

    a, b = map(inject, clocks)
    y = rng.normal(0, 0.0007, len(t)) - 0.019 * a
    split = t < 50
    train = (t[split], y[split] - 0.006 * b[split], clocks)
    if Monitor(*train, []).current.state() != "pending":
        raise ValueError("empty schedule resolved")
    for name, visible, scale, want in [
        ("repeating", True, 1, "supported"),
        ("quiet", True, 0, "contradicted"),
        ("isolated", True, t < 55, "contradicted"),
        ("masked", b == 0, 1, "pending"),
        ("blank interval", (t < 56) | (t > 68), 1, "supported"),
    ]:
        obs = (~split) & visible
        u, v = t[obs], (y - 0.006 * b * scale)[obs]
        sequence = list(replay(*train, u, v))
        if sequence[-1].state() != want or sequence[-1].state(bounded=True) != want:
            raise ValueError(name, sequence[-1])
        if name == "blank interval" and not any(
            x == z for x, z in itertools.pairwise(sequence)
        ):
            raise ValueError("gap changed evidence")
        if name == "masked" and any(x.state() != "pending" for x in sequence):
            raise ValueError("missing opportunities counted")
        if any(x.state(bounded=True) != "pending" for x in sequence[:2]):
            raise ValueError("bounded decision too early")
        print(name, sequence[-1].state(), sequence[-1].state(bounded=True))


if __name__ == "__main__":
    dense_prefix()
    scenarios()
