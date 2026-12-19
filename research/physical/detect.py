"""A detector sees exactly two timelines and the proposed periods for one host."""

import math
from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE),
    str(HERE.parent / "joint"),
    str(HERE.parent / "design"),
    str(HERE.parent / "selective"),
]
import clocks
import generate
import periods
import rivals
import selective

DROP = ("noise", "artifact", "activity", "binary", "blend", "other period")
ORIGINAL = ("K", "selective", "K_physics", "physics", "refined")
DIAGNOSTICS = tuple("without " + k for k in DROP)
ARMS = ORIGINAL + ("expanded", "both") + DIAGNOSTICS


def pair(p, r):
    if not math.isfinite(r) or not math.isfinite(p) or p <= 0:
        raise ValueError("Invalid ranking")
    return [float(p), round(float(r), 8)]


def omissions(k, t, options):
    lead = options[0]
    terms = rivals.competing(k, t, lead, options, rivals.repeat(k, t, lead))
    if set(terms) != set(DROP):
        raise ValueError("Changed rival mixture")
    return {
        "without " + name: pair(
            lead["period"],
            -logsumexp(np.minimum(8, [v for k, v in terms.items() if k != name])),
        )
        for name in DROP
    }


def forecast(first, later, bank, training=False):
    options = clocks.compare([first], bank)[0]
    chosen, reason = rivals.decide(first, later, options)
    if training:
        return chosen if chosen[0] is not None else None
    arms = dict.fromkeys(ARMS)
    additions = 0
    if chosen[0] is not None:
        p, rank = chosen
        k, t = map(clocks.prepare, (first, later))
        old = selective.rank(options[0]["fit"])
        delta, _ = selective.later(k, t, options[0])
        solo, _ = rivals.decide(first, None, options)
        arms.update(
            K=pair(p, old),
            selective=pair(p, old + delta),
            K_physics=solo,
            physics=chosen,
        )
        arms.update(omissions(k, t, options))
        arms["refined"] = pair(periods.resolve(first, later, options), rank)
        arms["expanded"] = chosen
        arms["both"] = arms["refined"]
    else:
        extended = generate.augment(first, bank)
        if extended[: len(bank)] != bank or len(extended) > len(bank) + 3:
            raise ValueError("Changed bank")
        extra = extended[len(bank) :]
        additions = len(extra)
        if extra:
            full = clocks.compare([first], extra)[0] + options
            full.sort(key=lambda fit: (bool(fit["alternatives"]), -fit["fit"]))
            new, _ = rivals.decide(first, later, full)
            if new[0] is not None:
                arms["expanded"] = new
                arms["both"] = pair(periods.resolve(first, later, full), new[1])
    return dict(scores=arms, reason=reason, extra=additions)
