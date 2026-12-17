"""Post-reveal diagnostics for held and surviving controls. Never changes votes."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "lattice"), str(HERE.parent / "joint17")]
import attribution
import bind
import model
from bind import read, sha


def series(work, token, tasks):
    path = work / "packet" / (token + ".npz")
    if sha(path) != tasks[token]:
        raise ValueError("changed photometry")
    with np.load(path, allow_pickle=False) as data:
        t, y, q = (data[k] for k in ("t", "y", "q"))
    good = np.isfinite(t + y) & (y > 0)
    t, y, q = t[good], y[good], q[good]
    for j in np.unique(q):
        y[q == j] /= np.median(y[q == j])
    return t, (1 - y) * 1e6, q


def selected(pred):
    j = pred["winners"][1]
    return pred["refits"][j], pred["outcomes"][str(j)]["fit"]


def block(t, depth, q, trial, fit):
    scene = model.Events(
        t,
        depth,
        q,
        trial["period"],
        trial["epoch"],
        trial["duration"] * 24 / 24,
        fit["n"],
    )
    noise = model._noise(t, depth, q)
    if noise is None:
        return None
    return scene.fit(fit["shape"], noise)


def inspect(work, token, pred, tasks, answer=None):
    t, y, q = series(work, token, tasks)
    trial, fit = selected(pred)
    out = {
        "score": fit["score"],
        "timing_limit": fit["timing_limit"],
        "divisor": fit["n"],
    }
    if answer is not None:
        # Change period and epoch only. Follow the very same subcycle.
        s = answer["p"] / answer["n"]
        h = answer["h"] + s * round((trial["epoch"] - answer["h"]) / s)
        aligned = dict(trial, period=fit["n"] * s, epoch=h)
        dt = trial["period"] / fit["n"] - s
        out["drift_minutes"] = [
            round(
                float(
                    1440 * (trial["epoch"] - h + dt * round((at - trial["epoch"]) / s))
                ),
                2,
            )
            for at in (t[0], t[-1])
        ]
    for name, mask in (("early", q <= 11), ("late", q > 11)):
        x, z, u = t[mask], y[mask], q[mask]
        ref = block(x, z, u, trial, fit)
        if not np.isclose(ref["extra"], fit[name]["extra"], rtol=1e-6):
            raise ValueError("original excess changed")
        vals = []
        missing = 0
        for quarter in np.unique(u):
            keep = u != quarter
            b = block(x[keep], z[keep], u[keep], trial, fit)
            if b is None:
                missing += 1
            else:
                vals.append(b["z"])
        out[name] = {
            "extra": round(ref["extra"], 1),
            "z": round(ref["z"], 3),
            "timing_bound": round(ref["timing_bound"], 1),
            "deleted_z_range": [round(min(vals), 3), round(max(vals), 3)]
            if vals
            else None,
            "unsupported_deletions": missing,
        }
        if answer is not None:
            adjusted = block(x, z, u, aligned, fit)
            if adjusted is not None:
                out[name].update(
                    aligned_extra=round(adjusted["extra"], 1),
                    aligned_z=round(adjusted["z"], 3),
                )
    return out


def diagnose(work):
    bind.check()
    if bind.receipt(work) != read(HERE / "receipt.json"):
        raise ValueError("changed answers")
    # Reuse the published least-squares audit with this round's receipts.
    attribution.HERE = HERE
    contributions = attribution.analyze(work)
    forecasts = read(work / "forecasts.json")
    tasks = read(work / "packet/tasks.json")
    answers = read(work / "answers.json")
    stars = read(work / "selection.json")
    with (work / "real/keb.csv").open() as f:
        rows = csv.DictReader(x.removeprefix("#") for x in f if not x.startswith("##"))
        periods = {}
        for r in rows:
            if float(r["period"] or 0) > 0:
                periods.setdefault(r["KIC"], []).append(float(r["period"]))
    survivors = {}
    for r in contributions:
        i = r["row"]
        a = answers[i]
        k = a["tokens"][r["control"]]
        pred = forecasts[k]
        r["holds"] = [name for name, x in pred["rivals"].items() if x["hold"]]
        if r["holds"] or r["control"] != "pure":
            continue
        original = forecasts[a["tokens"]["untouched"]]
        evidence = inspect(work, k, pred, tasks, a if r["short_matches"] else None)
        evidence["untouched_call"] = bool(original and original["rivals"])
        if evidence["untouched_call"]:
            trial, fit = selected(original)
            evidence["untouched_half_eb"] = any(
                abs(2 * trial["period"] / (fit["n"] * p) - 1) <= 0.0002
                for p in periods.get(stars[i], [])
            )
        survivors[str(i)] = evidence
    unlabelled = []
    for token, r in sorted(read(work / "real/key.json").items()):
        p = forecasts[token]
        if p and p["rivals"] and not any(v["hold"] for v in p["rivals"].values()):
            unlabelled.append(dict(inspect(work, token, p, tasks), group=r["group"]))
    return {
        "contributions": contributions,
        "surviving_pure": survivors,
        "unlabelled_references": unlabelled,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("work", type=Path)
    print(
        json.dumps(
            diagnose(parser.parse_args().work.resolve()),
            sort_keys=True,
            indent=2,
            allow_nan=False,
        )
    )
