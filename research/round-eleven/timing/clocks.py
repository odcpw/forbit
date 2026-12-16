"""No catalogue inputs. Estimate each conjunction using early or late samples alone."""

import sys
from pathlib import Path

import numpy as np
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "round-ten/seasons"))
from orbit import D, events, fit, require

DAY = 1440.0
PERIODS = 1 / np.linspace(0.1, 1.0, 32000)


def search(visits):
    t = np.concatenate([x for x, _ in visits])
    y = np.concatenate([z - median_filter(z, size=55) for _, z in visits])
    require(np.min(np.diff(t)) > 0.99 * D, "visit overlap")
    b = BoxLeastSquares(t, y).power(
        PERIODS,
        D * np.array([3, 5, 7, 9, 12]),
        method="fast",
        oversample=16,
    )
    i = np.argmax(b.power)
    return [float(col[i]) for col in (b.period, b.transit_time, b.duration)]


def early(visits):
    clock = search(visits)
    t, y = map(np.concatenate, zip(*visits, strict=True))
    other = [1e6, t[0] + 1e4, D]  # no second proposed train
    rows = list(events(t, y, clock, other))
    model = fit(rows)
    corrected = np.asarray(clock[:2])
    if model is not None:
        corrected += D * model[0][::-1]
    require(corrected[0] > 0 and np.all(np.isfinite(corrected)), "clock fit")
    return [clock[:2], corrected.tolist(), len(rows), float(t[-1])]


def shape(x, width, ingress):
    # Average a symmetric trapezoid over each two-minute integration.
    r = width * ingress

    def area(u):
        v = u + width / 2
        return (
            np.maximum(0, v) ** 2
            - np.maximum(0, v - r) ** 2
            - np.maximum(0, v - width + r) ** 2
            + np.maximum(0, v - width) ** 2
        ) / (2 * r)

    return (area(x + 1) - area(x - 1)) / 2


def native_center(time, flux, guess, width):
    """Fit one native-cadence event, in minutes. Keep the search clock out."""
    x = (time - guess) * DAY
    w = width * DAY
    keep = np.abs(x) <= 1.5 * w
    x, y = x[keep], flux[keep]
    if (
        len(x) < 0.85 * 1.5 * w
        or x[0] > -1.35 * w
        or x[-1] < 1.35 * w
        or np.diff(x).max() > 6.1
    ):
        return None
    base = np.median(y[abs(x) > w])
    depth = max(base - np.median(y[abs(x) < w / 4]), 1e-7)
    limit = min(90.0, 0.5 * w)

    def fit_shape(ingress):
        def residual(par):
            offset, slope, amp, center, duration = par
            return (
                y - offset - slope * x / w + amp * shape(x - center, duration, ingress)
            )

        return least_squares(
            residual,
            [base, 0.0, depth, 0.0, w],
            x_scale="jac",
            bounds=(
                [-np.inf, -np.inf, 0.0, -limit, 0.6 * w],
                [np.inf, np.inf, np.inf, limit, 1.7 * w],
            ),
        )

    solution = min(map(fit_shape, (0.1, 0.25, 0.5)), key=lambda f: f.cost)
    if not solution.success or abs(solution.x[3]) >= limit - 1:
        return None
    j = solution.jac
    if np.linalg.matrix_rank(j) < 5:
        return None
    var = np.diag(np.linalg.inv(j.T @ j)) * (2 * solution.cost / (len(x) - 5))
    require(np.isfinite(var).all() and np.all(var >= 0), "local covariance")
    depth_error, error = np.sqrt(var[2:4])
    if depth_error > 0 and solution.x[2] >= 8 * depth_error and error <= 2:
        return [float(guess + solution.x[3] / DAY), float(error)]
    return None


def later(visit, time, flux):
    period, epoch, width = search([visit])
    x = visit[0]
    center = 0.5 * (x[0] + x[-1])
    guesses = epoch + np.unique(np.rint((x - epoch) / period)) * period
    for guess in sorted(guesses, key=lambda g: abs(g - center)):
        ref = native_center(time, flux, guess, width)
        if ref is not None:
            return [period, *ref]
    return None
