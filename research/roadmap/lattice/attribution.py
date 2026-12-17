"""After reveal only. Attribute control failures without changing the trial."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "joint17")]
import model
from custody import check, read, sha


def decompose(t, y, delta, q, trial, fit, block):
    """Dense least squares check of the joint contrast at its original weights."""
    p, h, d = trial["period"], trial["epoch"], trial["duration"] * 24 / 24
    shape = fit["shape"]
    scene = model.Events(t, y, q, p, h, d, fit["n"])
    added = model.Events(t, delta, q, p, h, d, fit["n"])
    short, timing = model._profile(scene.x, scene.exposure, *shape)
    longer, _ = model._profile(scene.x, scene.exposure, 1.0, 0.20)
    tangent = scene.detrend(timing)
    tt = scene.total(tangent**2)

    def remove(a):
        a = scene.detrend(a)
        coeff = scene.total(a * tangent) / np.where(tt > 1e-12, tt, np.inf)
        return a - tangent * coeff[scene.idx]

    short, longer, full, part = map(remove, (short, longer, scene.y, added.y))
    hh = scene.total(short**2)
    ok = (hh > 0.3) & (scene.total(longer**2) > 0.3)
    weight = np.zeros(len(hh))
    noise = model._noise(t, y, q)
    for keep in (scene.anchor & ok, ~scene.anchor & ok):
        z = scene.total(short * full)[keep] / hh[keep]
        scale = max(noise, model._mad(z) * np.sqrt(np.median(hh[keep])))
        distance = np.abs(z - np.median(z)) * np.sqrt(hh[keep]) / scale
        weight[keep] = 1 / scale**2 / np.maximum(1, distance / 2.5)

    # Residualize the extra-depth column explicitly against all slow drift
    # columns. Use the same weights for both pieces of the response.
    days = scene.day
    segments = min(int(np.ptp(days) / 90), int((ok & ~scene.anchor).sum() // 3))
    x = segments * (days - days.min()) / np.ptp(days)
    basis = np.maximum(0, 1 - np.abs(x[:, None] - np.arange(segments + 1)))
    w = np.sqrt(weight[scene.idx])
    drift = (w * short)[:, None] * basis[scene.idx]
    g = w * longer * scene.anchor[scene.idx]
    r = g - drift @ np.linalg.lstsq(drift, g, rcond=1e-5)[0]
    background, addition = (r * w) @ np.column_stack([full - part, part]) / (r @ r)
    if not np.isclose(background + addition, fit[block]["extra"], rtol=1e-6, atol=1e-6):
        raise ValueError("decomposition failed to recover scored contrast")
    return [round(float(val), 1) for val in (background, addition)]


def analyze(work):
    check()
    receipt = read(HERE / "receipt.json")
    seal = read(HERE / "seal.json")
    tasks = read(work / "packet/tasks.json")
    if (
        sha(work / "answers.json") != receipt["answers"]
        or sha(work / "packet/tasks.json") != receipt["tasks"]
        or sha(work / "forecasts.json") != seal["forecasts.json"]
    ):
        raise ValueError("not the sealed trial")
    forecasts = read(work / "forecasts.json")

    def track(token):
        path = work / "packet" / (token + ".npz")
        if sha(path) != tasks[token]:
            raise ValueError("photometry changed")
        with np.load(path, allow_pickle=False) as a:
            return a["t"], a["y"], a["q"]

    catalogue = work / "real/keb.csv"
    if (
        sha(catalogue) != read(HERE / "references.json")["catalogues"]["keb.csv"]
        or sha(work / "selection.json")
        != read(HERE / "enrollment.json")["inputs"]["selection.json"]
    ):
        raise ValueError("changed catalogue or enrollment")
    with catalogue.open() as f:
        objects = csv.DictReader(
            x.removeprefix("#") for x in f if not x.startswith("##")
        )
        periods = {}
        for record in objects:
            if float(record["period"] or 0) > 0:
                periods.setdefault(record["KIC"], []).append(float(record["period"]))
    selected = read(work / "selection.json")
    rows = []
    cases = (
        (i, a, arm)
        for i, a in enumerate(read(work / "answers.json"))
        for arm in ("pure", "variable")
    )
    for i, a, arm in cases:
        token = a["tokens"][arm]
        f = forecasts[token]
        if not f:
            continue
        j = f["winners"][1]
        out = f["outcomes"][str(j)]
        fit = out["fit"]
        if out["flags"] or not fit or not fit["extra"]:
            continue
        if f["winners"][0] != j:
            raise ValueError("unexpected switch in control failure")
        t, y, q = track(token)
        t0, y0, q0 = track(a["tokens"]["untouched"])
        if not np.array_equal(t, t0, equal_nan=True) or not np.array_equal(q, q0):
            raise ValueError("unpaired exposures")
        use = np.isfinite(t + y) & (y > 0)
        t, y, y0, q = t[use], y[use], y0[use], q[use]
        scale = np.empty_like(y)
        for k in np.unique(q):
            scale[q == k] = np.median(y[q == k])
        full = (1 - y / scale) * 1e6
        delta = (y0 - y) / scale * 1e6
        trial = f["refits"][j]
        step = a["p"] / a["n"]
        ratio = trial["period"] / step
        row = {
            "row": i,
            "control": arm,
            "catalogued_eb": selected[i] in periods,
            "half_eb_period": any(
                abs(2 * trial["period"] / (fit["n"] * p) - 1) <= 0.0002
                for p in periods.get(selected[i], [])
            ),
            "divisor": fit["n"],
            "short_matches": abs(ratio / fit["n"] - 1) <= 0.0002,
            "long_on_injected_train": abs(ratio / max(1, round(ratio)) - 1) <= 0.0002,
        }
        for block, mask in (("early", q <= 11), ("late", q > 11)):
            row[block] = decompose(
                t[mask], full[mask], delta[mask], q[mask], trial, fit, block
            )
        rows.append(row)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("work", type=Path)
    print(
        json.dumps(
            analyze(parser.parse_args().work.resolve()), indent=2, allow_nan=False
        )
    )
