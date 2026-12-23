"""Post-score geometry of wrong associations. This never edits a forecast or label."""

import json
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import identify as f


def diagnose(prior, folder):
    forecast = f.sealed(folder, "forecasts")
    cases = f.arcs.data(prior, folder, start=224)
    picks = f.sealed(folder, "links")
    if f.matches(folder, cases, forecast)[0] != picks:
        raise ValueError("links changed")
    failed = []
    details = []
    gaps = []
    for i, ((key, train, test), (_, t, models), r) in enumerate(
        zip(cases, forecast, picks, strict=True), 1
    ):
        gaps.append(t - train[-1][0])
        if all(x is None for x in models):
            failed.append(i)
            continue
        if r.get("missing") or r["picks"][1][1] is None:
            continue
        b = (folder / (f.c.digest(f.query(models).encode()) + ".csv")).read_bytes()
        star = f.neighbours(b, t, models)[r["picks"][1][1]]
        target = f.arcs.direction([test[1:]])[0]
        p = models[1]
        dt = float(f.angular(target, p))
        ds = float(f.angular(star, p))
        # A later measurement can show motion even where one exposure cannot
        # separate the two positions. No new inputs to the scored decision.
        (raw,) = (
            p for p in folder.glob("mpc-*.json") if f.c.digest(p.read_bytes()) == key
        )
        nights = f.arcs.visits(json.loads(raw.read_bytes())[0]["ADES_DF"], f.Counter())
        (night,) = (v for v in nights.values() if v[0][0] == t)
        offsets = [
            dict(
                minutes=round(1440 * (r[0] - t), 2),
                star_distance_arcsec=round(
                    float(f.angular(star, f.arcs.direction([r[1:]])[0])), 4
                ),
            )
            for r in night
        ]
        later = sorted(v[0] for v in nights.values() if v[0][0] > t)
        followup = None
        if later:
            when, ra, dec = later[0]
            point = f.arcs.direction([[ra, dec]])[0]
            _, model = f.arcs.forecast(train, when)
            followup = dict(
                days_later=round(when - t, 4),
                displacement_arcsec=round(float(f.angular(target, point)), 4),
                forecast_error_arcsec=None
                if model is None
                else round(float(f.angular(model, point)), 4),
            )
        details.append(
            dict(
                row=i,
                star_arcsec=round(ds, 6),
                true_arcsec=round(dt, 6),
                margin_arcsec=round(ds - dt, 6),
                same_night=offsets,
                next_night=followup,
            )
        )
    return dict(
        failed_rows=failed,
        gap_days=np.round(np.percentile(gaps, [0, 50, 100]), 2).tolist(),
        gravity_false_links=details,
    )


if __name__ == "__main__":
    print(json.dumps(diagnose(*map(Path, sys.argv[1:])), indent=2))
