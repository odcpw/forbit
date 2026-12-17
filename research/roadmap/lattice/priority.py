"""Order a fixed pool of accepted extra dips. See Priority.md."""

from math import hypot, isfinite


def features(fit):
    """Compress a joint17 extra call to dimensionless (support, recurrence, disagreement)."""
    blocks = a, b = fit["early"], fit["late"]
    if not fit["extra"]:
        raise ValueError("review requires an accepted extra")
    for block in blocks:
        if not all(
            isfinite(block[k])
            for k in ("z", "extra", "timing_bound", "sigma", "consistency")
        ) or not (
            block["sigma"] > 0
            and block["timing_bound"] >= 0
            and 0 <= block["consistency"] <= 1
        ):
            raise ValueError("invalid block diagnostics")
    z = min(x["z"] - x["timing_bound"] / x["sigma"] for x in blocks)
    c = min(x["consistency"] for x in blocks)
    h = abs(a["extra"] - b["extra"]) / hypot(a["sigma"], b["sigma"])
    return max(0.0, z), c, h


def score(values):
    """Value of one review under a conservative two-moment working model."""
    z, c, h = values
    if not (all(map(isfinite, values)) and z >= 0 and 0 <= c <= 1 and h >= 0):
        raise ValueError("invalid review features")
    reliability = (z / hypot(z, max(1.0, h))) ** 2
    return reliability * c * (1 + 1 / hypot(1, z))


def ranked(features_list, ties):
    """Replay with anonymous features and the original sealed tie ranks."""
    if len(features_list) != len(ties) or len(set(ties)) != len(ties):
        raise ValueError("each review needs one unique tie rank")
    return sorted(range(len(ties)), key=lambda i: (-score(features_list[i]), ties[i]))


def order(cases):
    """Indices, best first. The caller owns eligibility and the common slot count."""
    return ranked([features(x["fit"]) for x in cases], [x["tie"] for x in cases])


def constrained(margin, value, k):
    """Best k by value with at most floor(k/20) new reviews. Inputs include tie breaks."""
    indices = list(range(len(margin)))
    if not isinstance(k, int) or not 0 <= k <= len(indices):
        raise ValueError("invalid occupied count")
    if sorted(margin) != indices or sorted(value) != indices:
        raise ValueError("orders must permute the same pool")
    baseline = set(margin[:k])
    remaining = k // 20
    chosen = []
    for i in value:
        if len(chosen) == k:
            break
        if i not in baseline:
            if not remaining:
                continue
            remaining -= 1
        chosen.append(i)
    return chosen
