"""Sequential forecasts on a fixed visit mask. Only the caller handles trial labels."""

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

NINE = Path(__file__).resolve().parents[2] / "round-nine"
sys.path.insert(0, str(NINE / "forecast"))
import predict as p


@dataclass(frozen=True)
class Look:
    """Cumulative log ratios at the end of one group of complete noise blocks."""

    scores: dict
    depth: bool
    covered: int
    positive: int
    bounded: tuple[float, float]

    def margins(self):
        others = [v for k, v in self.scores.items() if k != "pair"]
        pair = self.scores["pair"]
        return pair - max(others), logsumexp(others) - np.log(len(others)) - pair

    def state(self, threshold=20, bounded=False):
        code = self.reason(threshold, bounded)
        return code if code in ("supported", "contradicted") else "pending"

    def reason(self, threshold=20, bounded=False):
        if not np.isfinite(threshold) or threshold <= 1:
            raise ValueError("threshold must exceed one")
        if self.covered < 2:
            return "window"
        support, against = self.bounded if bounded else self.margins()
        if min(support, against) >= np.log(threshold):
            return "conflict"
        if against >= np.log(threshold):
            return "contradicted"
        if not self.depth:
            return "depth"
        if self.positive < 2:
            return "events"
        if support >= np.log(threshold):
            return "supported"
        return "uncertain"


def relative(scores):
    return np.asarray([scores["pair"] - v for k, v in scores.items() if k != "pair"])


def capped(delta):
    """Log of min(4, 1/4 + 3/4 times the one-step density ratio)."""
    return np.minimum(np.log(4), np.logaddexp(np.log(0.25), np.log(0.75) + delta))


def alternatives(u, banks):
    """Build late designs before observing flux, including each possible lone pulse."""
    future = p._bases(u, banks) if len(u) else p._bases(np.zeros(1), banks)[:, :0]
    m = len(banks[0])
    # Row zero in every Gram matrix contains the observed response.
    empty = len(future) + 1
    extra = [np.zeros(len(u))]
    models = {name: (cols, cols, 0.0) for name, cols in p.FAMILIES.items()}
    pair = p.FAMILIES["pair"]
    for j, label in enumerate("ab"):
        late = pair.copy()
        late[:, j] = empty
        models["lost_" + label] = (pair, late, 0.0)
        first = 1 + j * m
        weights, early, after = [], [], []
        for index, (period, epoch, _) in enumerate(banks[j]):
            cycles = np.rint((u - epoch) / period)
            pulse = future[index + first - 1]
            events = np.unique(cycles[pulse != 0])
            group = pair[pair[:, j] == index + first]
            for event in events if len(events) else [None]:
                row = group.copy()
                if event is None:
                    row[:, j] = empty
                else:
                    row[:, j] = empty + len(extra)
                    extra.append(pulse * (cycles == event))
                early.append(group)
                after.append(row)
                weights.extend([-np.log(max(1, len(events)))] * len(group))
        models["once_" + label] = (
            np.vstack(early),
            np.vstack(after),
            np.array(weights),
        )
    return np.vstack([future, extra]), models


def opportunities(t, y, mode):
    coverage, dips = [], []
    for i in (0, 1):
        period, epoch, width = mode[i]
        other = mode[1 - i]
        x = t - epoch
        center = np.abs(x - period * np.rint(x / period)) < 0.8 * (width / 2)
        # Setting every central sample below both sides isolates geometric coverage.
        coverage.append(p._events(t, -center.astype(float), mode[i], other))
        dips.append(p._events(t, y, mode[i], other))
    return min(coverage), min(dips)


class Monitor:
    """One fixed pair. Ingest later flux exactly once, in timestamp order."""

    def __init__(self, train_t, train_y, clocks, visit_times):
        t, y, c, u = [
            np.array(x, dtype=float) for x in (train_t, train_y, clocks, visit_times)
        ]
        if (
            any(not np.isfinite(a).all() for a in (t, y, c, u))
            or t.ndim != 1
            or u.ndim != 1
            or y.shape != t.shape
            or len(t) < 20
            or c.shape != (2, 3)
            or np.ptp(t) < 1
            or (len(u) and t[-1] >= u[0])
            or np.any(np.diff(t) <= 0)
            or np.any(np.diff(u) <= 0)
            or np.any(c[:, 2] <= 0)
            or np.any(c[:, 0] <= 2 * (c[:, 2] + p.D))
        ):
            raise ValueError("invalid sampling or clocks")
        residual = y - p.median_filter(y, size=101, mode="nearest")
        secondary = [p._secondary(t, residual, row) for row in c]
        banks = [p._cloud(t, x) for x in [*c, *secondary]]
        self.train, self.n = p._contrasts(t, np.vstack([-y, p._bases(t, banks)]))
        self.design, models = alternatives(u, banks)
        self.models = {}
        for name, (early, late, weight) in models.items():
            ll, mu = p._evidence(self.train, self.n, early)
            self.models[name] = (early, late, weight, logsumexp(ll + weight))
            if name == "pair":
                choice = np.argmax(ll)
                i, j = early[choice] - 1
                self.mode = np.array([banks[0][i], banks[1][j - len(banks[0])]])
                self.depth = bool(np.all(mu[choice] > 0))
        self.u, self.flux = u, np.empty_like(u)
        self.gram = np.zeros((len(self.design) + 1,) * 2)
        self.stops = []
        if len(u):
            # Never split a whitening or drift block. Preserve empty calendar looks.
            start = np.floor(u[0] / 1.5)
            blocks = ((np.floor(u / 1.5) - start) // 3).astype(int)
            self.stops = np.cumsum(np.bincount(blocks)).tolist()
        self.step = self.seen = 0
        self.bets = np.zeros((2, len(models)))
        self.current = Look(
            dict.fromkeys(["noise", *models], 0.0), self.depth, 0, 0, (0.0, 0.0)
        )

    def advance(self, times, flux):
        """A failed update leaves the accepted evidence and cursor unchanged."""
        if self.step >= len(self.stops):
            raise ValueError("visit already complete")
        stop = self.stops[self.step]
        ix = slice(self.seen, stop)
        t, y = self.u[ix], np.asarray(flux, dtype=float)
        if (
            not np.array_equal(t, times)
            or t.shape != y.shape
            or not np.isfinite(y).all()
        ):
            raise ValueError("expected next scheduled samples")
        if len(t):
            delta, rank = p._contrasts(t, np.vstack([-y, self.design[:, ix]]))
            g, n = self.gram + delta, self.n + rank
            scores = {"noise": 0.0}
            for name, (early, late, weight, base) in self.models.items():
                ll, _ = p._evidence(self.train, n, early, g, late)
                scores[name] = float(logsumexp(ll + weight) - base)
            if not np.isfinite(list(scores.values())).all():
                raise ArithmeticError("invalid predictive score")
            self.flux[ix] = y
            count = opportunities(self.u[:stop], self.flux[:stop], self.mode)
            delta_log = relative(scores) - relative(self.current.scores)
            self.bets += capped(np.stack((delta_log, -delta_log)))
            bounds = (
                float(min(self.bets[0])),
                float(logsumexp(self.bets[1]) - np.log(len(delta_log))),
            )
            self.current = Look(scores, self.depth, *count, bounds)
            self.gram, self.n = g, n
        self.seen, self.step = stop, self.step + 1
        return self.current


def replay(t, y, clocks, u, v):
    """Follow a recorded visit without stopping at the first crossing."""
    if np.shape(u) != np.shape(v):
        raise ValueError("missing or extra flux samples")
    monitor = Monitor(t, y, clocks, u)
    for stop in monitor.stops:
        ix = slice(monitor.seen, stop)
        yield monitor.advance(u[ix], v[ix])
