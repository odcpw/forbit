"""Exact pre-outcome planning. No dependency on survey jobs or access to labels."""

import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binom


def digest(obj):
    raw = json.dumps(obj, allow_nan=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(raw.encode()).hexdigest()


def require(test, message):
    if not test:
        raise ValueError(message)


def chance(p):
    return type(p) in (float, int) and 0 <= p <= 1


def endpoint(e, n, alpha):
    """Exact probability of passing a directional test at the specified alternative."""
    require(type(n) is int and 0 < n <= 1_000_000, "invalid independent sample size")
    method = e["test"]
    if method == "paired":
        g, l = e["gain"], e["loss"]
        require(chance(g) and chance(l) and g > l and g + l <= 1, "invalid discordance rates")
        d = np.arange(n + 1)
        # At d discordances reject when the one-sided exact sign test passes.
        # Integrate over the random number of discordances, including zero.
        k = binom.isf(alpha, d, 0.5).astype(int)
        k -= (binom.sf(k - 1, d, 0.5) <= alpha)
        prob = binom.pmf(d, n, g + l) @ binom.sf(k, d, g / (g + l))
        return dict(power=float(np.clip(prob, 0, 1)))
    null, alt = e["null"], e["alternative"]
    require(chance(null) and 0 < null < 1 and chance(alt), "invalid rates")
    x = np.arange(n + 1)
    if method == "lower" and alt < null:
        k = int(np.count_nonzero(binom.cdf(x, n, null) <= alpha)) - 1
        return dict(maximum=k, power=float(binom.cdf(k, n, alt)))
    if method == "higher" and alt > null:
        k = int(np.count_nonzero(binom.sf(x - 1, n, null) > alpha))
        return dict(minimum=k, power=float(binom.sf(k - 1, n, alt)))
    raise ValueError("unsupported test or wrong direction")


def design(plan):
    tests, samples = plan["tests"], plan["samples"]
    require(bool(tests) and {e["sample"] for e in tests.values()} == set(samples),
            "declare each sample and endpoint")
    alpha = 0.05 / len(tests)
    results = {name: endpoint(e, samples[e["sample"]], alpha) for name, e in tests.items()}
    # A union bound, not a product. Endpoints can share subjects.
    joint = max(0.0, 1 - sum(1 - row["power"] for row in results.values()))
    return dict(plan_sha256=digest(plan), alpha_per_endpoint=alpha, endpoints=results,
                joint_power_floor=joint, powered=joint >= 0.90)


def preflight(plan, groups, spent):
    """One row per independent block. Shared endpoints name the same group."""
    report = design(plan)
    require(groups.keys() == plan["samples"].keys(), "sample mismatch")
    seen = set(spent)
    require(all(isinstance(x, str) and x.strip() for x in seen), "missing exclusion key")
    counts = {}
    for name, rows in groups.items():
        require(isinstance(rows, list), "expected block list")
        for block in rows:
            require(isinstance(block, str) and block.strip() and block not in seen,
                    "missing, repeated or previously used block")
            seen.add(block)
        counts[name] = len(rows)
    return dict(report, roster_sha256=digest(groups), observed=counts,
                ready=report["powered"] and counts == plan["samples"])


def authorize(plan, groups, spent):
    report = preflight(plan, groups, spent)
    require(report["ready"], "blocked before scoring: inadequate power or support")
    return report


if __name__ == "__main__":
    # Planning only. Only authorize() with a real roster can admit a run.
    for path in sys.argv[1:]:
        print(path, json.dumps(design(json.loads(Path(path).read_bytes())), indent=2))
