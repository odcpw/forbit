"""Retrospective, duration-free contrast limits for the giant in row 16."""

import json
import sys
from pathlib import Path

import numpy as np
from astropy import constants as const
from astropy import units as u
from astropy.io import fits
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit import SAMPLE, digest, require, science, transit


def windows(series, centers):
    t, f = series[:2]
    for c in centers:
        lo, hi = np.searchsorted(t, c + np.array([-7, 7]) / 24)
        times = 24 * (t[lo:hi] - c)
        flux = f[lo:hi]
        i = np.flatnonzero(abs(times) <= 2)
        l = np.flatnonzero(times <= -4)
        r = np.flatnonzero(times >= 4)
        if len(i) < 4 or min(len(l), len(r)) < 3 or np.ptp(series[4, lo:hi]):
            continue
        # For every core point interpolate linearly between the two shoulder means.
        x, y = times[i], times[np.r_[l, r]]
        a = (x - times[l].mean()) / (times[r].mean() - times[l].mean())
        w = np.column_stack(
            [
                np.broadcast_to((1 - a[:, None]) / len(l), (len(i), len(l))),
                np.broadcast_to(a[:, None] / len(r), (len(i), len(r))),
            ]
        ) / len(i)
        require(np.all(w >= 0) and np.isclose(w.sum(), 1), "pair weights")
        delta = flux[np.r_[l, r]][None, :] - flux[i, None]
        yield float(np.sum(w * delta) * 1e6), x[:, None], y[None, :], w


def span(x, y, weights, error):
    """Upper bound on mean positive squared-time increase in hours squared.

    Allow each exposure its own ±15 minutes. For fixed exposure offsets,
    the difference of squares is affine in the common clock error. The
    weighted sum of positive parts is convex. Check both endpoints.
    """
    return max(
        np.sum(
            weights
            * np.maximum(
                0,
                (abs(y - shift) + 0.25) ** 2
                - np.maximum(abs(x - shift) - 0.25, 0) ** 2,
            )
        )
        for shift in (-error, error)
    )


def limit(k, h):
    """Bound the weighted contrast for any monotone quadratic limb law."""
    require(0 < k < np.sqrt(0.5) and np.all(h >= 0), "geometry range")
    d = np.minimum(1, np.sqrt(h))
    # The same normalized brightness profile applies to all exposures.
    laws = np.array(
        [
            np.minimum(k**2, k * h / (np.pi * (1 - k**2))),
            1.2 * k**2 * d * (2 - d),
            2 * k**2 * d**2,
        ]
    )
    return np.max(laws.mean(axis=1)) / (1 - 2 * k**2)


def run(archive):
    sample = (archive / "sample.json").read_bytes()
    require(digest(sample) == SAMPLE, "wrong cohort")
    row = sorted(json.loads(sample), key=lambda e: e["sha256"])[15]
    path = archive / (row["ident"] + ".fits")
    require(digest(path.read_bytes()) == row["sha256"], "wrong light curve")
    with fits.open(path) as hdus:
        data = transit.series(hdus[1].data, "observed")
    clock = science.timefit(data, row["ext"])
    period, epoch = clock["period"], clock["epoch"]
    centers = epoch + period * np.unique(np.rint((data[0] - epoch) / period))
    events = list(windows(data, centers))
    values = np.array([v for v, *_ in events])
    require(len(values) >= 3, "insufficient coverage")
    amplitude = values.mean()
    omitted = (values.sum() - values) / (len(values) - 1)
    controls = []
    for hour in range(24, 1441, 24):
        for sign in (-1, 1):
            group = [v for v, *_ in windows(data, centers + sign * hour / 24)]
            if len(group) >= len(values):
                controls.append(np.mean(group))

    # Round the most permissive catalogue combination outwards.
    radius = 11.58 * const.R_sun
    speed = (
        (2 * np.pi * const.G * 3.19 * const.M_sun / (period * u.day)) ** (1 / 3)
        / radius
    ).to_value(1 / u.h)
    scale = (const.R_jup / radius).to_value(u.one)
    bounds = {}
    for err in (0, 1, 2, 4):
        h = speed**2 * np.array([span(x, y, wt, err) for _, x, y, wt in events])

        def ceiling(r, h=h):
            return limit(r * scale, h) * 1e6

        bounds[str(err)] = {
            "ppm_at_3rj": round(float(ceiling(3)), 1),
            "rj_to_match_mean": round(
                brentq(lambda r: ceiling(r) - amplitude, 0.001, 15), 3
            ),
        }
    return {
        "events_ppm": np.round(values, 1).tolist(),
        "mean_ppm": round(float(amplitude), 1),
        "omit_one_range_ppm": np.round([omitted.min(), omitted.max()], 1).tolist(),
        "shifted_ppm": np.round(controls, 1).tolist(),
        "by_max_center_error_hours": bounds,
    }


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1]) / "kepler"), indent=2, sort_keys=True))
