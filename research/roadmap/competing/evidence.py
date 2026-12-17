"""Locked paired decision for a single challenger. No inference on ranked queues."""

import json
from math import comb, expm1, log

import numpy as np
from scipy.stats import binom

N = 384
CAP = 40
STRESS = 32
ALPHA = 0.025


def verdict(test, queue, physical):
    w, l = test["wins"], test["losses"]
    log_e = w * log(1.5) + l * log(0.5)
    sign = sum(comb(w + l, i) for i in range(w, w + l + 1)) / 2 ** (w + l)
    old, new = queue["peak"], queue["cone"]
    gates = {
        "gain": (w - l) >= 20,
        "mean_evidence": log_e >= log(1 / ALPHA),
        "sign_check": sign <= ALPHA,
        "searched_controls": test["complete_controls"] >= 359,
        "harm": test["harm"] <= 2,
        "baseline_long": test["baseline_long"] >= 202,
        "long_preservation": test["long_loss"] <= 4,
        "long_extra": test["long_extra_change"] <= 0,
        "strong": test["strong_change"] >= 0,
        "queue_faint": new["correct_faint"] > old["correct_faint"],
        "queue_total": new["correct_faint"] + new["correct_strong"]
        >= old["correct_faint"] + old["correct_strong"],
        "queue_wrong": new["off_target"] <= old["off_target"],
        "references": sum(p["lost"] for p in physical.values()) == 0,
    }
    return {
        "gates": gates,
        "passes": all(gates.values()),
        "promoted": False,
        "gain": (w - l) / N,
        "gain_lower": max(-1, 2 * expm1((log_e - log(1 / ALPHA)) / N)),
        "log_e": log_e,
        "sign_tail": sign,
        "harm_boundary_tail": float(binom.cdf(test["harm"], N, 0.02)),
        "long_loss_boundary_tail": float(binom.cdf(test["long_loss"], N, 0.03)),
    }


def power():
    # Conditional on d disagreements, wins are binomial under this
    # illustration only. Sum exact probability over the triangular grid.
    d, w = np.tril_indices(N + 1)
    l = d - w
    keep = (
        (w - l >= 20)
        & (w * log(1.5) + l * log(0.5) >= log(1 / ALPHA))
        & (binom.sf(w - 1, d, 0.5) <= ALPHA)
    )
    win, loss = 0.10, 0.025
    gain = binom.pmf(d, N, win + loss) * binom.pmf(w, d, win / (win + loss))
    return {
        "illustrative_gain_only": float(gain[keep].sum()),
        "two_harms": float(binom.cdf(2, N, 0.02)),
        "four_losses": float(binom.cdf(4, N, 0.03)),
        "five_losses": float(binom.cdf(5, N, 0.03)),
    }


if __name__ == "__main__":
    print(json.dumps(power(), indent=2))
