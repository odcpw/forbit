"""Independent analysis of a closed comparison. Requires Python and SciPy, no GPU."""

import json, hashlib
from scipy.stats import binomtest, beta


def identity(obj):
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def correct(x, truth, edges):
    if not x["passed"]:
        return False
    peak = x["peak"]
    p = truth["period"]
    if abs(peak["period"] / p - 1) > 0.0002:
        return False
    phase = (peak["epoch"] - truth["epoch"] + p / 2) % p - p / 2
    return all(
        abs(phase + round((t - peak["epoch"]) / p) * (peak["period"] - p))
        <= truth["width"] / 2
        for t in edges
    )


def quantify(rows, plan):
    if (
        len(rows) != plan["hosts"]
        or len({r["gaia"] for r in rows}) != len(rows)
        or len({r["digest"] for r in rows}) != len(rows)
    ):
        raise ValueError("incomplete or duplicated comparison")
    signals = rows[: plan["signals"]]

    def pair(r):
        return [
            correct(r["signal"][m], r["truth"], r["edges"])
            for m in ("baseline", "candidate")
        ]

    outcomes = list(map(pair, signals))
    wins = outcomes.count([False, True])
    losses = outcomes.count([True, False])
    prob = (
        binomtest(wins, wins + losses, 0.5, alternative="greater").pvalue
        if wins + losses
        else 1.0
    )
    conditions = {}
    for name in ("signal", "unchanged", "surrogate", "spots", "binary"):
        group = [r for r in rows if name in r]
        if len(group) != (
            len(signals)
            if name == "signal"
            else len(rows) // 2
            if name in ("spots", "binary")
            else len(rows)
        ):
            raise ValueError("missing controls")
        conditions[name] = [
            sum(r[name][m]["passed"] for r in group) for m in ("baseline", "candidate")
        ]
    # Control families share the same hosts. Count a host only once, including shared triggers.
    any_false = [
        sum(any(r[c][m]["passed"] for c in ("unchanged", "surrogate")) for r in rows)
        for m in ("baseline", "candidate")
    ]
    upper = (
        float(beta.ppf(0.95, any_false[1] + 1, len(rows) - any_false[1]))
        if any_false[1] < len(rows)
        else 1.0
    )
    grouped = [[sum(v[j] for v in outcomes[g::4]) for j in range(2)] for g in range(4)]
    correct_totals = [sum(v[j] for v in outcomes) for j in range(2)]
    wrong = [n - k for n, k in zip(conditions["signal"], correct_totals)]
    gates = dict(
        superiority=bool(
            prob <= plan["alpha"] and (wins - losses) >= plan["gain"] * len(signals)
        ),
        controls=upper <= plan["upper_limit"],
        contaminants=all(
            conditions[c][1] <= conditions[c][0] for c in ("binary", "spots")
        ),
        aliases=wrong[1] <= wrong[0],
        groups=all(a - b <= plan["max_loss"] * (len(signals) // 4) for a, b in grouped),
    )
    return dict(
        wins=wins,
        losses=losses,
        p=float(prob),
        recovered=correct_totals,
        passing=conditions,
        wrong_period=wrong,
        groups=grouped,
        control_hosts=any_false,
        upper95=upper,
        gates=gates,
        eligible_for_review=all(gates.values()),
        promoted=False,
    )


if __name__ == "__main__":
    import sys
    from pathlib import Path

    x = json.loads(Path("comparison.json").read_bytes())
    if identity(x) != sys.argv[1] or identity(
        quantify(x["rows"], x["plan"])
    ) != identity(x["summary"]):
        raise SystemExit("measurement or score mismatch")
    print(json.dumps(x["summary"], indent=2))
