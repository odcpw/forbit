"""Post-reveal stress checks. Keep the selected period, widths and baselines."""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sparse
from sparse import NAMES, audit, read, require, seal, sha


def grid(t, epoch, period, width, steps):
    for step in range(steps):
        h = epoch + step * period / steps
        cycles = np.rint((t - h) / period).astype(int)
        hit = np.abs(t - h - period * cycles) <= width / 2
        yield hit, cycles


def sizes(hit, cycles):
    _, counts = np.unique(cycles[hit], return_counts=True)
    return [len(counts), int(sum(counts > 1))]


def placements(t, base, relative, width):
    epoch, period = relative
    windows = grid(t, epoch, period, width, int(period / width))
    hit, cycles = next(windows)
    minimum = sizes(hit, cycles)
    yield hit, cycles
    for mask, n in windows:
        if np.any(mask & ~base):
            continue
        if all(x >= y for x, y in zip(sizes(mask, n), minimum, strict=True)):
            yield mask, n


def inputs(work):
    require(sparse.freeze(work) == read(HERE / "sparse-lock.json"), "sparse lock")
    values = [r for r in sparse.census(work) if r[:2] == ("faint", "ztf")]
    ((_, _, _, t, rows, _, group, base, events),) = values
    spec = read(work / "ephemeris.json")
    trials = {}
    for j, name in enumerate(NAMES):
        phase = spec["phase"] if j else 0
        for clock, (h, p) in zip(
            ("refit", "original"), spec["predictions"][:2], strict=True
        ):
            key = f"{name}_{clock}"
            trials[key] = list(
                placements(t, base, (h + p * phase, p), spec["widths"][j])
            )
            require(
                np.array_equal(trials[key][0][0], events[name][1][clock]),
                "window convention",
            )
            require(np.max(np.sum([m for m, _ in trials[key]], axis=0)) <= 1, "overlap")
    return spec, t, rows, group, base, trials


def design(work):
    trials = inputs(work)[-1]
    return {
        "catalogues": {
            name: sha(work / "known" / name) for name in ("eb.csv", "nss.csv")
        },
        "methods": {
            name: sha(HERE / name)
            for name in (
                "shifts.py",
                "Shifts.md",
                "sparse-lock.json",
                "sparse-seal.json",
            )
        },
        "placements": {
            k: seal([[np.flatnonzero(m).tolist(), n[m].tolist()] for m, n in v])
            for k, v in trials.items()
        },
    }


def by_cycle(loss, mask, n):
    return [np.median(loss[mask & (n == k)]) for k in np.unique(n[mask])]


def median_ppm(values):
    return round(float(np.median(values)) * 1e6) if len(values) else None


def diagnostics(work, t, rows, base, mask):
    g = sparse.positions(work)[0][0][0]
    pos = sparse.coordinates(
        g, audit.Time(t + audit.BKJD, format="jd", scale="tdb").jyear
    )

    def col(name):
        return np.array([float(r[name]) for r in rows])

    actual = audit.SkyCoord(col("ra"), col("dec"), unit="deg")
    measures = {
        "separation_arcsec": actual.separation(pos).arcsec,
        "limit_minus_mag": col("limitmag") - col("mag"),
        "chi": col("chi"),
        "sharp": col("sharp"),
    }
    return {
        k: [
            np.round(np.quantile(a[s], [0.1, 0.5, 0.9]), 4).tolist()
            for s in (mask, base)
        ]
        for k, a in measures.items()
    }


def measure(work):
    require(design(work) == read(HERE / "shifts-lock.json"), "controls")
    require(
        sha(HERE / "sparse-results.json")
        == read(HERE / "sparse-seal.json")["measurements"],
        "measurements",
    )
    spec, t, rows, groups, base, trials = inputs(work)
    good, loss = sparse.normalized("ztf", rows, groups, base)
    require(good.all(), "missing ZTF flux")
    results = {}
    for key, windows in trials.items():
        hit, n = windows[0]
        event, clock = key.split("_")
        scores = [np.median(by_cycle(loss, m, c)) for m, c in windows]
        original = by_cycle(loss, hit, n)
        record = read(HERE / "sparse-results.json")["faint"]["surveys"]["ztf"][event]
        require(
            [round(float(x) * 1e6) for x in original] == record["cycle_ppm"][clock],
            "changed depth",
        )
        entry = {
            "matched": len(scores) - 1,
            "as_deep": sum(int(x >= scores[0]) for x in scores[1:]),
            "prediction_ppm": median_ppm(original),
            "control_median_ppm": median_ppm(scores[1:]),
        }
        if event == "primary":
            entry["quality"] = diagnostics(work, t, rows, base, hit)
            filters = np.array([r["filtercode"] for r in rows])
            entry["filters"] = {}
            for band in sorted(set(filters)):
                m = hit & (filters == band)
                entry["filters"][str(band)] = [
                    int(m.sum()),
                    sizes(m, n)[0],
                    median_ppm(by_cycle(loss, m, n)),
                ]
            entry["drop_cycle_ppm"] = sorted(
                median_ppm(np.delete(original, k)) for k in range(len(original))
            )
        results[key] = entry
    omissions = []
    for h, p in spec["predictions"][2:-1]:
        hit, n = next(grid(t, h, p, spec["widths"][0], 1))
        omissions.append(
            [int(hit.sum()), sizes(hit, n)[0], median_ppm(by_cycle(loss, hit, n))]
        )
    require(len(omissions) == 17, "omission count")
    results["omit_kepler_event"] = omissions
    results["dr4"] = {
        k: len(audit.table(work / "known" / (k + ".csv"))) for k in ("eb", "nss")
    }
    return results


if __name__ == "__main__":
    mode, folder = sys.argv[1:]
    operation = {"freeze": design, "measure": measure}[mode]
    print(
        json.dumps(operation(Path(folder)), sort_keys=True, indent=2, allow_nan=False)
    )
