"""Five paired feasibility requirements and power under one explicit planning law."""

import json
from math import log

import numpy as np
from scipy.stats import binom

N = 384
MIN_PAIR = 288
MIN_GOOD = 93
MAX_FALSE = 7
ALPHA = 0.025


def verdict(supported, good, harm, wins, losses):
    log_e = wins * log(1.5) + losses * log(0.5)
    mc = float(binom.sf(wins - 1, wins + losses, 0.5))
    gates = {
        "support": supported >= MIN_PAIR,
        "recovery": good >= MIN_GOOD,
        "pure": harm <= MAX_FALSE,
        "discordance": mc <= ALPHA,
        "gain": log_e >= log(1 / ALPHA),
    }
    return {
        "gates": gates,
        "feasible": all(gates.values()),
        "promoted": False,
        "log_e": log_e,
        "sign_tail": mc,
        "yield_tail": float(binom.sf(good - 1, N, 0.20)),
        "risk_reference": float(binom.cdf(harm, supported, 0.05))
        if supported
        else None,
    }


def plan():
    # Mutually exclusive host probabilities:
    # unsupported .2, joint only .225, prior only .075, both .075,
    # pure false alarm .01, other jointly supported .415.
    d = np.arange(N + 1)
    need_sign = 1 + binom.ppf(1 - ALPHA, d, 0.5)
    need_gain = np.ceil((log(1 / ALPHA) - d * log(0.5)) / log(3))
    marginal = {
        "support": binom.sf(MIN_PAIR - 1, N, 0.80),
        "recovery": binom.sf(MIN_GOOD - 1, N, 0.30),
        "pure": binom.cdf(MAX_FALSE, N, 0.01),
    }
    for k, c in [("discordance", need_sign), ("gain", need_gain)]:
        marginal[k] = binom.pmf(d, N, 0.30) @ binom.sf(c - 1, d, 0.75)
    # Sum over (M,D,T). A cumulative sum over T leaves a table indexed
    # by remaining non-discordant hosts and required shared successes.
    r = d[:, None]
    t = d[None, :]
    h = np.maximum(r - t, 0)
    shared = binom.pmf(t, r, 0.15) * binom.cdf(MAX_FALSE, h, 0.02)
    at_least = np.cumsum(shared[:, ::-1], axis=1)[:, ::-1]
    need = np.maximum(need_sign, need_gain).astype(int)
    # W|D and T|M,D are conditionally independent.
    wd = binom.pmf(t, r, 0.75) * (t >= need[:, None])
    joint = 0.0
    for m in range(MIN_PAIR, N + 1):
        chance = np.sum(
            wd[: m + 1] * at_least[m - d[: m + 1, None], np.maximum(MIN_GOOD - t, 0)],
            axis=1,
        )
        joint += binom.pmf(m, N, 0.8) * (binom.pmf(d[: m + 1], m, 0.375) @ chance)
    return {
        "marginals": marginal,
        "lower_bound": 1 - sum(1 - p for p in marginal.values()),
        "joint": joint,
        "recovery_boundary": binom.sf(MIN_GOOD - 1, N, 0.2),
        "risk_boundary": binom.cdf(MAX_FALSE, MIN_PAIR, 0.05),
    }


if __name__ == "__main__":
    print(json.dumps(plan(), indent=2, allow_nan=False))
