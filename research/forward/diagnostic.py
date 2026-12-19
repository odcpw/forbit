"""Compare individual-timing forecasts against two plain straight lines."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import transits as tr

NAMES = ("plain_line", "inverse_variance")


def fit(folder, inputs, r, clock):
    if not clock:
        return None
    if clock["linear_fallback"]:
        return {key: clock["box"] for key in NAMES}
    times = []
    for s, name, count in zip(
        r["sectors"][:2],
        r["products"][:2],
        clock["linear"]["events"],
        strict=True,
    ):
        path = folder / "fits" / name
        tr.require(tr.digest(path) == inputs[name], "early data drift")
        centers = tr.measurements(tr.native_flux(path, s, r["tic"]), r)
        tr.require(len(centers) == count, "timing extraction changed")
        times.extend(centers)
    t, errors = np.array(times).T
    n = np.rint((t - t[0]) / r["period"])
    X = np.column_stack([np.ones(len(t)), n])
    models = {}
    for key, weight in zip(
        NAMES, (np.ones(len(t)), 1 / np.maximum(errors, 1e-8)), strict=True
    ):
        epoch, period = np.linalg.lstsq(
            X * weight[:, None], (t - t[0]) * weight, rcond=None
        )[0]
        models[key] = dict(epoch=float(t[0] + epoch), period=float(period))
    return models


def freeze(folder):
    early = tr.load(HERE / "forecasts.json")
    tr.require(early["roster"] == tr.digest(HERE / "roster.json"), "changed panel")
    rows = {}
    for r, p in zip(
        tr.load(HERE / "roster.json")["targets"], early["rows"], strict=True
    ):
        tr.require(r["tic"] == p["tic"], "target")
        rows[str(r["tic"])] = fit(folder, early["inputs"], r, p["clock"])
    return dict(forecast_sha256=tr.digest(HERE / "forecasts.json"), rows=rows)


def comparison(panel):
    token = tr.digest(HERE / "forecasts.json")
    path = HERE / "straight.json"
    tr.require(
        tr.digest(path) + " straight-forecasts"
        in (HERE / "seals.sha256").read_text().splitlines(),
        "changed diagnostic",
    )
    simple = tr.load(path)
    early = tr.load(HERE / "forecasts.json")
    tr.require(
        simple["forecast_sha256"] == token
        and early["roster"] == tr.digest(HERE / "roster.json"),
        "changed inputs",
    )
    for r, p, test in zip(
        tr.load(HERE / "roster.json")["targets"], early["rows"], panel, strict=True
    ):
        tr.require(r["tic"] == p["tic"] == test["tic"], "target")
        clock = p["clock"]
        ref = test["measured"]
        row = dict(planet=r["planet"], measured=len(ref))
        if len(ref) < 2:
            yield dict(row, status="too few measured" if clock else "no early clock")
            continue
        models = simple["rows"][str(r["tic"])]
        values = [np.median([abs(e[k]) for e in ref]) for k in tr.METHODS]
        for name in NAMES:
            delta = [
                tr.distance(
                    models[name], e["btjd"], clock["box"]["epoch"], r["period"]
                )[1]
                for e in ref
            ]
            values.append(np.median(np.abs(delta)))
        status = "fallback" if clock["linear_fallback"] else "fitted"
        gap = np.median([e["btjd"] for e in ref]) - clock["last_training_time"]
        yield dict(
            row,
            status=status,
            forecast_days=round(float(gap), 2),
            **dict(
                zip(
                    ("baseline", "period", "joint", "regression", *NAMES),
                    [round(float(x), 6) for x in values],
                    strict=True,
                )
            ),
        )


def audit():
    late = tr.load(HERE / "timing.json")
    tr.require(
        late["forecast_sha256"] == tr.digest(HERE / "forecasts.json"),
        "changed forecasts",
    )
    heads = [
        "planet",
        "last_sector",
        "measured",
        "status",
        "baseline",
        "period",
        "joint",
        "regression",
        *NAMES,
        "forecast_days",
    ]
    out = csv.DictWriter(sys.stdout, fieldnames=heads, lineterminator="\n")
    out.writeheader()
    for r, record in zip(
        tr.load(HERE / "roster.json")["targets"], comparison(late["rows"]), strict=True
    ):
        out.writerow(dict(record, last_sector=r["sectors"][2]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--freeze", type=Path, metavar="ARCHIVE")
    args = p.parse_args()
    if args.freeze:
        print(
            json.dumps(freeze(args.freeze), indent=2, sort_keys=True, allow_nan=False)
        )
    else:
        audit()
