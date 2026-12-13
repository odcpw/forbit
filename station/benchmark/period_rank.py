"""Development challenger. All proposal selection is confined to early data."""

import numpy as np


def evidence(depths, errors):
    """Student t(4) likelihood gain for a common nonnegative depth over zero."""
    y, s = np.asarray(depths, float), np.asarray(errors, float)
    if len(y) < 5 or np.any(s <= 0) or not np.isfinite(y + s).all():
        return -np.inf
    mu = max(0.0, float(np.median(y)))
    for _ in range(8):
        weights = 1 / (4 * s * s + (y - mu) ** 2)
        mu = max(0.0, float(weights @ y / weights.sum()))
    return float(
        2.5 * np.sum(np.log1p((y / s) ** 2 / 4) - np.log1p(((y - mu) / s) ** 2 / 4))
    )


def rank(early, trials):
    import transit

    if np.any(early[4] > transit.PARAMS["last_training_quarter"]):
        raise ValueError("Selection must never see later quarters")
    scores = []
    for model in trials:
        events = transit.events(
            early, model["period"], model["duration"], model["epoch"]
        )
        scores.append(
            evidence([v["depth_ppm"] for v in events], [v["error_ppm"] for v in events])
        )
    return (
        int(np.argmax(scores))
        if max(scores) > 0
        else int(np.argmax([m["snr"] for m in trials]))
    )


def summarize(rows, reference, results):
    """Look at labels only after the selector has finished on every development host."""
    groups = {}
    missed = dict(n=0, unavailable=0, period_recovered=0, passed=0)
    for row in rows:
        if row["split"] != "development" or "excluded" in row:
            continue
        k = row["kepid"]
        for kind, ref in reference[k].items():
            v = results[k][kind]
            if ref["passes"] != v["passes"] or ref["fits"] != v["fits"]:
                raise ValueError("Baseline did not reproduce")
            g = groups.setdefault(
                kind, dict(n=0, original=0, challenger=0, gained=0, lost=0)
            )
            a, b = ref["passes"][0], v["challenger"]
            g["n"] += 1
            g["original"] += a
            g["challenger"] += b
            g["gained"] += b and not a
            g["lost"] += a and not b
            if kind != "CONFIRMED" or a:
                continue
            truth = row["koi_period"]
            ratio = ref["fits"][0]["period"] / truth
            if min(abs(ratio / z - 1) for z in (1, 0.5, 2)) < 0.01:
                continue
            props = row["proposals"][kind]
            missed["n"] += 1
            missed["unavailable"] += all(
                abs(p / truth - 1) >= 0.0005
                for p in [*props["peaks"], props["early_bls"]]
            )
            missed["period_recovered"] += abs(v["period"] / truth - 1) < 0.0002
            missed["passed"] += b
    return dict(groups=groups, wrong_period=missed)
