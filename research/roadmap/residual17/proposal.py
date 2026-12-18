"""Research #17. Reseed a failed short-train residual search, at most once."""

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lattice"))
import generate


def propose(t, depth, q, trials, incumbent, info):
    """Return (new clock or None, diagnostics). None keeps the expanded clock.

    The six refits, incumbent and generate.propose diagnostics must come from
    the same early observations. No late data or adjudication flags enter here.
    """
    if t.ndim != 1 or t.shape != depth.shape or t.shape != q.shape:
        raise ValueError("expected equal-length series")
    if not np.all(np.isfinite(q) & (q <= 11)):
        raise ValueError("early quarters only")
    if len(trials) != 6:
        raise ValueError("expected the six early refits")
    if info["reason"] != "unsupported_train" or info["step"] is not None:
        return None, {"reason": "retain"}

    # The top seed already failed. Use descending early box SNR, stable on ties.
    # Once one train passes the existing support check, take its decision even
    # if the excess-depth test fails. Never pick the best score across seeds.
    ranked = sorted(trials, key=lambda peak: -peak["snr"])
    for rank, seed in enumerate(ranked[1:], start=2):
        clock, result = generate.propose(t, depth, q, [seed], 0)
        if result["reason"] == "unsupported_train":
            continue
        diag = {**result, "seed_rank": rank}
        if result["reason"] == "same_events":
            # In the singleton call, "same" refers to this seed, which may
            # be a different train from the original expanded incumbent.
            clock = {k: float(seed[k]) for k in ("period", "epoch", "duration")}
        if clock is None:
            return None, diag
        period = clock["period"]
        difference = math.remainder(clock["epoch"] - incumbent["epoch"], period)
        if (
            abs(period / incumbent["period"] - 1) < 0.0002
            and abs(difference) < 0.5 * clock["duration"]
        ):
            return None, {**diag, "reason": "agreement"}
        return clock, {**diag, "reason": "propose"}
    return None, {"reason": "unsupported_train"}
