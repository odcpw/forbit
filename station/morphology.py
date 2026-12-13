"""Conservative shape check for stitched KBONUS long-cadence data."""

from functools import lru_cache
import math

import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares

from common import fb
import science
import transit
import vetting


def window(a, period, days, epoch):
    t, flux, _, noise, quarter = a
    phase = ((t - epoch + period / 2) % period - period / 2) / days
    use = abs(phase) < 1.6
    if use.sum() < 80 or np.count_nonzero(abs(phase) < 0.3) < 10:
        return None
    # Compress each quarter separately so a delete-one-quarter fit costs
    # the same irrespective of the number of observed transits.
    quarters, group = np.unique(quarter[use], return_inverse=True)
    if len(quarters) < 3:
        return None
    cell = group * 128 + np.clip(np.floor((phase[use] + 1.6) * 40).astype(int), 0, 127)
    w = (1e6 * noise[use]) ** -2
    sums = np.stack(
        [
            np.bincount(cell, weights=v, minlength=128 * len(quarters)).reshape(-1, 128)
            for v in (w, w * phase[use], w * (1 - flux[use]) * 1e6)
        ],
        axis=1,
    )
    total = sums.sum(0)
    half = 0.0204336 / (2 * days)

    def solve(bins):
        weight, wx, wy = bins[:, bins[0] > 0]
        x, y = wx / weight, wy / weight
        center = y[abs(x) < 0.25]
        if len(x) < 32 or len(center) < 4 or np.median(center) <= 0:
            raise ValueError("Unresolved center")

        def residual(params):
            # width at half depth; ingress/width=1 is the triangular limit.
            width, ratio, shift, amp, base = params
            ingress = width * ratio

            def integral(z):
                v = np.clip(abs(z) - 0.5 * (width - ingress), 0, ingress)
                return np.sign(z) * (
                    np.minimum(abs(z), 0.5 * (width + ingress)) - v * v / (2 * ingress)
                )

            model = (integral(x - shift + half) - integral(x - shift - half)) / (
                2 * half
            )
            return (base + amp * model - y) * np.sqrt(weight)

        fit = least_squares(
            residual,
            [1, 0.25, 0, np.median(center), 0],
            loss="soft_l1",
            bounds=([0.55, 0.02, -0.32, 0, -np.inf], [1.65, 1, 0.32, np.inf, np.inf]),
            x_scale="jac",
        )
        if (
            not fit.success
            or np.any(fit.active_mask[[0, 2, 3]])
            or not np.isfinite(fit.x).all()
        ):
            raise ValueError("Unconstrained shape")
        width, ratio = fit.x[:2]
        return np.array([(1 - ratio) / (1 + ratio), width * (1 + ratio) * days * 24])

    try:
        flat, hours = solve(total)
        leave = np.stack([solve(total - part) for part in sums])
    except (ValueError, np.linalg.LinAlgError):
        return None
    errors = leave.std(axis=0) * math.sqrt(len(quarters) - 1)
    return dict(
        quarters=len(quarters),
        flat=round(float(flat), 4),
        flat_error=round(float(errors[0]), 4),
        hours=round(float(hours), 4),
        hours_error=round(float(errors[1]), 4),
        resolved=bool(flat - 2 * errors[0] > 0.20 and leave[:, 0].min() > 0.20),
    )


@lru_cache(maxsize=128)
def measure(run):
    doc = fb.read(fb.resolve(run))
    r = doc["result"]
    path = fb.files({"curve": doc["inputs"]["curve"]})["curve"]
    with fits.open(path) as h:
        if h[0].header["KEPLERID"] != r["kic"] or h[0].header["HLSPID"] != "KBONUS-BKG":
            raise ValueError("Kepler identity mismatch")
        a = vetting.samples(h[1].data)
    a = a[:, np.argsort(a[0])]
    cov = {}
    fit = science.timefit(a, r, uncertainty=cov)
    timing = None
    if fit and fit["fit"] and cov and abs(fit["period"] / r["period"] - 1) < 0.0002:
        timing = dict(
            period=fit["period"],
            epoch=fit["epoch"],
            period_error_s=fit["period_error_s"],
            epoch_error_s=round(math.sqrt(max(0, cov["epoch_var"])) * 86400, 3),
        )
    early = a[4] <= transit.PARAMS["last_training_quarter"]
    # Both windows use the original frozen CPU period and epoch. The timing
    # refinement is descriptive and cannot move either window to a better phase.
    parts = [
        window(a[:, w], r["period"], r["hours"] / 24, r["epoch"])
        for w in (early, ~early)
    ]
    return dict(
        early=parts[0], late=parts[1], timing=timing, odd_even_z=r["odd_even_z"]
    )
