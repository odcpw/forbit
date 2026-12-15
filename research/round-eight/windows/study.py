"""Check nominal and alias predictions on the later TESS observing windows."""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from data import EARLY, LATE, acquire, arguments, controls, curve, require
from forecast import calibrate, chunk, earlier, profile, status

RECEIPT = "3d9f4f0f39c4f2c55bd75383e04afc808738e7e9471016886c94bdc11f87905c"


def early_events(row):
    count, events = row[0], row[-1]
    return np.array([events[k] for k in sorted(events)[: 2 * count // 3]]).T


def training(times, series):
    t, e = times
    clock = earlier(t - 2457000, e)
    signal = calibrate(clock, series)
    return clock, signal, max(series[1], t[-1] - 2457000)


def score(series, clock, signal, scale, tally, checks):
    start, stop = series[:2]
    for offset in (0, 0.5, 0.25, 0.75):
        for n, center, sigma in clock.centers(start, stop, offset):
            role = (
                ("odd" if n % 2 else "even")
                if offset == 0
                else ("extra" if offset == 0.5 else "quarter")
            )
            if signal is None:
                tally[role]["calibration_hold"] += 1
                continue
            sigma *= scale
            d = chunk(series, center, signal.width)
            outcome = status(d, sigma, signal)
            tally[role][outcome] += 1
            if checks and offset == 0:
                # Remove all cadences across the predicted transit. The gap
                # must be uninformative even with both shoulders intact.
                gap = tuple(x[abs(d[0]) > 0.6 * signal.width] for x in d)
                tally["remove_core"][status(gap, sigma, signal)] += 1
            if checks and offset == 0.5:
                # Add an actual transit model before assessing a counterfactual
                # half-period light curve. Preserve all gaps and error bars.
                t, f, e = d
                drop = signal.depth * profile(t, signal.width)
                for name, factor in (("insert_dip", 1), ("insert_shallow", 0.25)):
                    synthetic = (t, f * (1 - factor * drop), e)
                    tally[name][status(synthetic, sigma, signal)] += 1


def decision(tally, extra="extra"):
    even, odd, at_half, quarter = (tally[k] for k in ("even", "odd", extra, "quarter"))
    parity = min(even["dip"], odd["dip"]) >= 3
    missed = even["quiet"] + odd["quiet"]
    control_clean = quarter["dip"] == 0
    resolved = parity and not missed and control_clean
    return {
        "both_parities": parity,
        "favor_period": resolved and at_half["quiet"] >= 3 and not at_half["dip"],
        "favor_half": resolved and at_half["dip"] >= 3 and not at_half["quiet"],
    }


def compare(rows, files, root, kind, scale=1, checks=False):
    combined = defaultdict(Counter)
    stars = Counter()
    inserted = Counter()
    delays = []
    after_ground = []
    for i, row in enumerate(rows):

        def load(s, name, digest, row=row):
            return curve(root / name, digest, row, s, kind)

        selected = [(s, name, d) for (j, s, name), d in files.items() if j == i]
        [first] = [r for r in selected if r[0] in EARLY]
        clock, signal, end = training(early_events(row), load(*first))
        stars["calibration_hold"] += int(signal is None)
        tally = defaultdict(Counter)
        last = end
        ground_stop = max(t for t, _ in row[-1].values()) - 2457000
        for s, name, digest in selected:
            if s not in LATE:
                continue
            data = load(s, name, digest)
            require(data[0] > max(last, ground_stop), "overlapping observations")
            delays.append(data[0] - end)
            after_ground.append(data[0] - ground_stop)
            last = data[1]
            score(data, clock, signal, scale, tally, checks)
        stars.update(decision(tally))
        if checks:
            inserted.update(decision(tally, "insert_dip"))
        for k, v in tally.items():
            combined[k].update(v)
    result = {
        "test_light_curves": len(delays),
        "min_days_since_training": int(min(delays)),
        "min_days_after_ground_series": int(min(after_ground)),
        "systems": stars,
        "predicted_windows": combined,
    }
    if checks:
        removed = combined["remove_core"]
        require(
            set(removed) == {"gap"}
            and sum(removed.values())
            == sum(
                v
                for k in ("even", "odd")
                for status_name, v in combined[k].items()
                if status_name != "calibration_hold"
            ),
            "missing-window control",
        )
        result["injected_systems"] = inserted
    return result


def main(a):
    rows = controls(a.five, a.six, a.seven)
    receipt, files = acquire(rows, a.root, a.fetch)
    require(receipt == RECEIPT, "different TESS snapshot")
    return {
        "systems": len(rows),
        "ground_training_times": sum(2 * row[0] // 3 for row in rows),
        "calibration_light_curves": len(rows),
        "tess_products": len(files),
        "distinct_test_sectors": len({s for _, s, _ in files if s in LATE}),
        "snapshot_sha256": receipt,
        "pdcsap": compare(rows, files, a.root, "PDCSAP_FLUX", checks=True),
        "double_uncertainty": compare(rows, files, a.root, "PDCSAP_FLUX", scale=2),
        "sap": compare(rows, files, a.root, "SAP_FLUX"),
        "production_eligible": False,
    }


if __name__ == "__main__":
    print(json.dumps(main(arguments()), indent=2, sort_keys=True, allow_nan=False))
