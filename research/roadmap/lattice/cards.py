"""Public commitments to assignments and anonymous forecast fields, without clocks."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import ndtri

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "competing")]
from evaluate import ARMS, outcome
from priority import features


def digest(value):
    raw = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(raw.encode()).hexdigest()


def design(answers, references, tasks):
    rank = {k: i for i, k in enumerate(sorted(tasks))}
    return digest(
        [
            [
                a["n"],
                a["timing"],
                a["rotation"],
                *[rank[a["tokens"][arm]] for arm in ARMS],
            ]
            for a in answers
        ]
        + [[r["group"], rank[k]] for k, r in sorted(references.items())]
    )


def decision_values(o):
    result = outcome(o)
    if "margin" in result:
        result["features"] = list(features(o["fit"]))
    return result


def card(p, tie, present):
    """Exactly the part of a vote the scorer can produce before unblinding."""
    if p is None:
        return {"tie": tie, "present": present}
    scan = {k: v for k, v in p["info"].items() if k not in ("step", "residue")}
    return {
        "tie": tie,
        "pick": p["winners"],
        "trials": p["trials"],
        "snr": [x["snr"] for x in p["refits"]],
        "scores": p["scores"],
        "scan": scan,
        "checks": {k: decision_values(v) for k, v in p["outcomes"].items()},
    }


def forecast_digest(predictions, tasks):
    return digest(
        [
            card(predictions[k], i, tasks[k] is not None)
            for i, k in enumerate(sorted(tasks))
        ]
    )


def verify(rows, slots, receipt, seal):
    assignments = []
    tracks = []
    for row in rows:
        if "group" in row:
            assignments.append([row["group"], row["track"]["tie"]])
            t = row["track"]
            if set(t.get("match", {})) != set(t.get("checks", {})):
                raise ValueError("reference decisions")
            tracks.append(t)
        else:
            values = [row["arms"][a] for a in ARMS]
            assignments.append(
                [row["n"], row["timing"], row["rotation"], *[v["tie"] for v in values]]
            )
            for arm, t in zip(ARMS, values, strict=True):
                if arm == "untouched" or "pick" not in t:
                    continue
                if not set(t["clock"]) <= set(t["period"]) <= set(range(len(t["snr"]))):
                    raise ValueError("clock without a matching period")
                if set(t["period"]) & set(t.get("multiple", [])):
                    raise ValueError("reference multiple is the true period")
            tracks.extend(values)
    if digest(assignments) != receipt["design"] or len(tracks) != slots:
        raise ValueError("wrong arm assignment")
    ordered = sorted(tracks, key=lambda t: t["tie"])
    if (
        digest(
            [
                {
                    k: v
                    for k, v in t.items()
                    if k not in ("period", "clock", "peak", "multiple", "match")
                }
                for t in ordered
            ]
        )
        != seal["cards"]
    ):
        raise ValueError("anonymous forecasts changed")
    for i, t in enumerate(ordered):
        if i != t["tie"]:
            raise ValueError("missing or repeated forecast")
        if "pick" not in t:
            continue
        snr, scores = t["snr"][:6], t["scores"]
        if len(snr) != 6 or len(scores) != 6:
            raise ValueError("changed proposal count")
        base = snr.index(max(snr))
        viable = [s for s in scores if s is not None]
        if viable and max(viable) >= 3 and viable.count(max(viable)) == 1:
            base = scores.index(max(viable))
        a = t["scan"]
        reason = a["reason"]
        if a["masks"]:
            threshold = max(3.0, float(-ndtri(0.05 / a["masks"])))
            if not np.isclose(a["threshold"], threshold, rtol=1e-12, atol=0):
                raise ValueError("changed scan threshold")
            weak = a["max_score"] < a["threshold"]
            ambiguous = a["tied"] or (
                a["alias_gap"] is not None and a["alias_gap"] <= 0.5
            )
            if reason not in (
                {"weak"}
                if weak
                else {"ambiguous"}
                if ambiguous
                else {"same_events", "propose"}
            ):
                raise ValueError("invalid switch gate")
        elif reason not in (
            "coverage",
            "unsupported_train",
            "unsupported_incumbent",
            "unsupported_design",
            "singular",
        ):
            raise ValueError("missing scan")
        j, k = t["pick"]
        if (
            j != base
            or (k != j) != (reason == "propose")
            or k not in range(len(t["snr"]))
            or len(t["snr"]) != 6 + int(k == 6)
            or set(t["checks"]) != {str(j), str(k)}
        ):
            raise ValueError("inconsistent decisions")
