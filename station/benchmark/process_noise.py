"""Exponential Gaussian process for irregular, heteroscedastic Kepler time series."""

import numpy as np
from scipy.linalg import cho_solve_banded, cholesky_banded


def mad(y):
    return 1.4826 * np.median(np.abs(y - np.median(y)))


class Noise:
    """An independent OU process and offset per quarter, in fractional flux units.

    The inverse latent covariance Q is tridiagonal even across irregular gaps.
    C^-1 = W - W (Q + W)^-1 W, W = inverse white variance.
    Fit scale on robust first differences without using any transit period.
    """

    def __init__(self, curve):
        self.t, flux, err, _, self.quarters = curve
        if (
            len(flux) < 20
            or np.any(np.diff(self.t) <= 0)
            or not np.isfinite(curve[:3]).all()
            or np.any(err <= 0)
            or not np.isfinite(self.quarters).all()
        ):
            raise ValueError("Invalid light curve")
        self.segments = []
        self.stats = []
        self.weights = np.empty_like(flux, dtype=float)
        diag = np.empty_like(self.weights)
        off = np.zeros_like(self.weights)
        values = 1.0 - flux
        cuts = np.r_[0, 1 + np.flatnonzero(np.diff(self.quarters)), len(self.t)]
        for i, j in zip(cuts[:-1], cuts[1:]):
            if j - i < 12:
                raise ValueError("Insufficient quarter")
            sl = slice(i, j)
            self.segments.append(sl)
            t = self.t[sl]
            y = values[sl]
            # Exclude gaps when estimating adjacent-sample noise. Fit both
            # scales separately for each window. The timescale is fixed.
            dt = np.diff(t)
            adjacent = np.diff(y)[dt < 2 * np.median(dt)]
            white = max(1e-7, mad(adjacent) / np.sqrt(2))
            red = np.sqrt(max(0.0, mad(y) ** 2 - white**2))
            self.stats.append(
                dict(white_ppm=float(1e6 * white), red_ppm=float(1e6 * red))
            )
            self.weights[sl] = 1 / (white * err[sl] / np.median(err[sl])) ** 2
            # A tiny red floor avoids a singular state representation in
            # the white limit without subtracting two near-identical signals.
            variance = max(red, 0.001 * white) ** 2
            phi = np.exp(-dt / 0.4)
            precision = 1 / (-np.expm1(-2 * dt / 0.4) * variance)
            diag[i] = 1 / variance
            diag[i + 1 : j] = precision
            diag[i : j - 1] += phi * phi * precision
            off[i : j - 1] = -phi * precision
        self.factor = cholesky_banded(np.stack([diag + self.weights, off]), lower=True)
        self.dc = self.inverse(np.ones_like(flux))
        self.datum = self.project(values)
        # Robustification is confined to the proposal stage.
        scale = max(1.0, mad(self.datum))
        self.fold = np.clip(self.datum / scale, -12, 12)

    def inverse(self, x):
        w = self.weights if x.ndim == 1 else self.weights[:, None]
        return w * (
            x - cho_solve_banded((self.factor, True), w * x, check_finite=False)
        )

    def project(self, x):
        """Precision action after marginalizing independent flat continua."""
        out = self.inverse(x)
        for sl in self.segments:
            u = self.dc[sl]
            if x.ndim == 2:
                u = u[:, None]
            out[sl] -= u * (out[sl].sum(axis=0) / u.sum())
        return out

    def information(self, templates):
        h = self.project(templates)
        return np.array(
            [np.einsum("ij,i->j", templates[s], self.datum[s]) for s in self.segments]
        ), np.array([np.einsum("ij,ij->j", templates[s], h[s]) for s in self.segments])
