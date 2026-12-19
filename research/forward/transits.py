"""Predict known transits from two earlier sectors. Reserve the last sector for testing."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter
from scipy.stats import binom, t as student

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path[:0] = [str(BASE / "round-eight/transfer"), str(BASE / "physical")]
from spoc import load, require, retrieve, sha
import periods

# Two different historical modules are called clocks. Import the old timing
# reader under its own name so it cannot silently replace the joint detector.
spec = importlib.util.spec_from_file_location(
    "native", BASE / "round-eleven/timing/clocks.py"
)
native = importlib.util.module_from_spec(spec)
spec.loader.exec_module(native)
DAY = 1440.0
METHODS = ("box", "period", "joint", "linear")


def digest(path):
    return sha(path.read_bytes())


def native_flux(path, sector, tic):
    raw = path.read_bytes()
    with fits.open(path, memmap=False) as hdus:
        # Some SPOC products carry CHECKSUM but no separate DATASUM.
        # Check the original HDU words including header and block padding.
        end = 0
        for hdu in hdus:
            layout = hdu.fileinfo()
            require(layout["hdrLoc"] == end and "CHECKSUM" in hdu.header, "HDU layout")
            start = end
            end = layout["datLoc"] + layout["datSpan"]
            total = int(np.frombuffer(raw[start:end], dtype=">u4").sum(dtype=np.uint64))
            while total > 0xFFFFFFFF:
                total = (total & 0xFFFFFFFF) + (total >> 32)
            require(total == 0xFFFFFFFF, "FITS checksum")
        require(end == len(raw), "trailing data")
        h, ext = hdus[0].header, hdus[1].header
        require(
            h["TELESCOP"] == "TESS"
            and h["TICID"] == ext["TICID"] == tic
            and h["SECTOR"] == sector
            and ext["TIMESYS"] == "TDB"
            and ext["BJDREFI"] == 2457000
            and ext["BJDREFF"] == 0
            and abs(ext["TIMEDEL"] * 86400 - 120) < 1e-4
            and ext["TIMEREF"] == "SOLARSYSTEM"
            and ext["TIMEUNIT"] == "d"
            and ext.get("TIMEZERO", 0) == 0
            and ext.get("SECTOR", sector) == sector,
            "TESS identity, time system or checksum",
        )
        a = hdus[1].data
        t, f, err = (
            a[k].astype(float) for k in ("TIME", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR")
        )
        good = (a["QUALITY"] == 0) & np.isfinite(t + f + err) & (f > 0) & (err > 0)
        t, f, err = t[good], f[good], err[good]
        require(np.all(np.diff(t) > 0), "cadence order")
        if len(t) < 6000 or np.ptp(t) < 15:
            return None
        return t, f / np.median(f) - 1, err / np.median(f)


def measurements(visit, row):
    """Find a phase from this sector alone, independent of any forecasts."""
    t, f, _ = visit
    p, width = row["period"], row["hours"] / 24
    high = f - median_filter(f, size=2 * int(width * DAY) + 1)
    box = BoxLeastSquares(t, high).power([p], [width * 0.85], oversample=50)
    phase = box.transit_time[0]
    events = []
    for i in np.unique(np.rint((t - phase) / p)):
        result = native.native_center(t, f, phase + i * p, width)
        if result:
            events.append(result)
    return events


def linear_fit(a, b, row):
    """Bayesian GLS with one sector-wide random intercept per observing visit."""
    groups = [measurements(visit, row) for visit in (a, b)]
    if min(map(len, groups)) < 2:
        return None
    t, e = np.array(groups[0] + groups[1]).T
    n = np.rint((t - t[0]) / row["period"])
    if np.any(np.diff(n) < 1) or np.any(
        abs(t - t[0] - n * row["period"]) > row["period"] / 4
    ):
        return None
    offset = int(np.rint(n.mean()))
    X = np.column_stack((np.ones(len(t)), n - offset))
    j = np.arange(len(t)) >= len(groups[0])
    V = np.diag(e**2 + 1.0) + np.equal.outer(j, j).astype(float)
    pivot = t[0] + offset * row["period"]
    y = (t - pivot - X[:, 1] * row["period"]) * DAY
    W = np.linalg.solve(V, X)
    cov = np.linalg.inv(X.T @ W)
    delta = cov @ (W.T @ y)
    residual = y - X @ delta
    df = 4 + len(y) - 2
    scale = (4 + residual @ np.linalg.solve(V, residual)) / df
    return dict(
        epoch=float(pivot + delta[0] / DAY),
        period=float(row["period"] + delta[1] / DAY),
        cov=cov.tolist(),
        scale=float(scale),
        df=df,
        events=list(map(len, groups)),
    )


def forecast(a, b, row):
    t, y, e = (np.concatenate(col) for col in zip(a, b, strict=True))
    labels = np.repeat([0, 1], [len(a[0]), len(b[0])])
    k = periods.clocks.prepare(("K", t, y, e, labels, None, None))
    fits = periods.clocks.clocks(k, None, [row["period"]])[0]
    if not fits:
        return None
    lead = fits[0]
    p = lead["period"]
    mid = (t[0] + t[-1]) / 2
    lead["epoch"] += np.rint((mid - lead["epoch"]) / p) * p
    baseline = dict(epoch=float(lead["epoch"]), period=float(p))
    data = periods._trains(k, lead, False)
    fit = None if data is None else periods._fit(data, (2, 0))
    joint = baseline
    if fit:
        updated = periods._refined(k, lead, (2, 0), fit)
        joint = {name: float(updated[name]) for name in baseline}
    line = linear_fit(a, b, row)
    return dict(
        box=baseline,
        period=dict(baseline, period=joint["period"]),
        joint=joint,
        linear=line or baseline,
        linear_fallback=line is None,
        refined=fit is not None,
        last_training_time=float(t[-1]),
    )


def interval(clock, cycle, reference_error=0.0):
    x = np.array([1.0, cycle])
    variance = clock["scale"] * (x @ clock["cov"] @ x + 2 + reference_error**2)
    return float(student.ppf(0.95, clock["df"]) * np.sqrt(variance))


def distance(clock, center, anchor, period):
    # One common integer event label. A changed model does not get to
    # choose a different transit number after seeing the reference.
    number = round((center - anchor) / period)
    cycle = number - round((clock["epoch"] - anchor) / period)
    return cycle, float((clock["epoch"] + cycle * clock["period"] - center) * DAY)


def measure(visit, row, early):
    require(visit[0][0] > early["last_training_time"] + 240, "visit overlap")
    observations = measurements(visit, row)
    result = []
    for center, sigma in observations:
        record = dict(btjd=center, error_minutes=sigma)
        for name in METHODS:
            model = early[name]
            cycle, delta = distance(model, center, early["box"]["epoch"], row["period"])
            record[name] = delta
            if "cov" in model:
                record["half90"] = interval(model, cycle, sigma)
        result.append(record)
    return result


def summarize(rows):
    eligible = [r for r in rows if len(r["measured"]) >= 2]
    require(eligible, "no measured stars")
    events = [x for r in eligible for x in r["measured"]]
    medians = {}
    scores = {}
    for method in METHODS:
        values = [[abs(x[method]) for x in r["measured"]] for r in eligible]
        v = medians[method] = np.array([np.median(x) for x in values])
        scores[method] = dict(
            median_minutes=float(np.median(v)),
            p90=float(np.quantile(v, 0.9)),
            above15=int((v > 15).sum()),
            events_outside15=sum(abs(x[method]) > 15 for x in events),
        )

    def compare(name, base):
        a, b = medians[name], medians[base]
        w, l = int((a < b - 1e-6).sum()), int((a > b + 1e-6).sum())
        prob = float(binom.sf(w - 1, w + l, 0.5)) if w + l else 1.0
        tests = dict(
            coverage=len(eligible) >= max(20, 0.8 * len(rows)),
            paired=prob <= 0.01,
            gain=np.median(b) - np.median(a) >= 1,
            tail=scores[name]["p90"] <= scores[base]["p90"],
            hosts=scores[name]["above15"] <= scores[base]["above15"],
            events=scores[name]["events_outside15"] <= scores[base]["events_outside15"],
        )
        return dict(
            wins=w,
            losses=l,
            p=prob,
            criteria={k: bool(v) for k, v in tests.items()},
            passed=all(tests.values()),
        )

    timed = [x for x in events if "half90" in x]
    fractions = [
        float(np.mean([abs(x["linear"]) <= x["half90"] for x in r["measured"]]))
        for r in eligible
        if "half90" in r["measured"][0]
    ]
    return dict(
        hosts=len(rows),
        eligible=len(eligible),
        events=len(events),
        scores=scores,
        period_vs_box=compare("period", "box"),
        joint_vs_box=compare("joint", "box"),
        linear_vs_box=compare("linear", "box"),
        linear_vs_joint=compare("linear", "joint"),
        linear_covered=sum(abs(x["linear"]) <= x["half90"] for x in timed),
        interval_hosts=len(fractions),
        mean_host_coverage=float(np.mean(fractions)) if fractions else None,
        intervals=len(timed),
        promoted=False,
    )


def archive(folder, targets, indices, download):
    jobs = [
        (folder, (r["sectors"][i], f"{r['tic']:016d}", r["products"][i]))
        for r in targets
        for i in indices
    ]
    if download:
        (folder / "fits").mkdir(parents=True, exist_ok=True)
        with ThreadPoolExecutor(3) as pool:
            receipts = list(pool.map(retrieve, jobs))
        require(all(receipts), "missing products, retry without replacement")
    return {name: digest(folder / "fits" / name) for _, (_, _, name) in jobs}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["forecast", "test"])
    p.add_argument("folder", type=Path)
    p.add_argument("--download", action="store_true")
    a = p.parse_args()
    roster = HERE / "roster.json"
    targets = load(roster)["targets"]
    training = a.action == "forecast"
    if not training:
        file = HERE / "forecasts.json"
        doc = load(file)
        require(
            doc["roster"] == digest(roster) and len(doc["rows"]) == len(targets),
            "changed enrollment",
        )
        require(
            digest(file) + " transit-forecasts"
            in (HERE / "seals.sha256").read_text().splitlines(),
            "no forecast seal",
        )
        require(
            archive(a.folder, targets, (0, 1), False) == doc["inputs"],
            "changed training products",
        )
    files = archive(a.folder, targets, (0, 1) if training else (2,), a.download)
    out = dict(roster=digest(roster), inputs=files, rows=[])
    for i, r in enumerate(targets):

        def read(j):
            path = a.folder / "fits" / r["products"][j]
            require(digest(path) == files[path.name], "changed file")
            return native_flux(path, r["sectors"][j], r["tic"])

        if training:
            first, second = read(0), read(1)
            estimate = (
                None if first is None or second is None else forecast(first, second, r)
            )
            out["rows"].append(dict(tic=r["tic"], clock=estimate))
        else:
            visit = read(2)
            record = doc["rows"][i]
            require(record["tic"] == r["tic"], "changed host")
            early = record["clock"]
            observations = (
                measure(visit, r, early) if visit is not None and early else []
            )
            out["rows"].append(dict(tic=r["tic"], measured=observations))
    if not training:
        out.update(forecast_sha256=digest(file), summary=summarize(out["rows"]))
    print(json.dumps(out, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
