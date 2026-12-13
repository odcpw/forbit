"""Portable, network-optional Kepler recovery challenge. No observatory dependencies."""

import argparse
import hashlib
import io
import json
import platform
import sys
from pathlib import Path
from urllib.request import urlopen

import astropy
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
import batman
import numpy as np
import scipy
from scipy.ndimage import median_filter
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parent
SEED = 40317
TOLERANCE = 0.0002


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(control, cache, offline):
    parts = []
    for record in control["files"]:
        url = record["url"]
        if not url.startswith("https://archive.stsci.edu/missions/kepler/lightcurves/"):
            raise ValueError("Unexpected host")
        path = cache / url.split("/")[-1]
        if path.is_file():
            raw = path.read_bytes()
        elif offline:
            raise FileNotFoundError(path)
        else:
            with urlopen(url, timeout=60) as f:
                raw = f.read(8 * 1024**2)
        if sha(raw) != record["sha256"]:
            raise ValueError("Archive or cached file changed: " + path.name)
        with fits.open(io.BytesIO(raw)) as h:
            q = h[0].header["QUARTER"]
            if q != record["quarter"] or h[0].header["KEPLERID"] != int(
                control["kepid"]
            ):
                raise ValueError("Target or quarter mismatch")
            d = h[1].data
            t, y, e = [
                d[name].astype(float)
                for name in ("TIME", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR")
            ]
            ok = (d["SAP_QUALITY"] == 0) & np.isfinite(t + y + e) & (e > 0) & (y > 0)
            t, y, e = t[ok], y[ok], e[ok]
            if len(y) < 800 or np.any(np.diff(t) <= 0):
                raise ValueError("Insufficient coverage or unordered data")
            y /= median_filter(y, 101)
            scale = 1.4826 * np.median(abs(y - np.median(y)))
            if not scale > 0:
                raise ValueError("Missing noise estimate")
            parts.append(
                np.array(
                    [
                        t,
                        y,
                        scale * np.maximum(e / np.median(e), 0.5),
                        y,
                        np.full_like(t, q),
                    ]
                )
            )
        if not path.exists():
            path.write_bytes(raw)
    a = np.hstack(parts)
    if (
        np.any(np.diff(a[0]) <= 0)
        or len(set(a[4][a[4] <= 11])) < 2
        or len(set(a[4][a[4] > 11])) < 2
    ):
        raise ValueError("Need two disjoint train and two test quarters")
    return a


def cases(row, a):
    """One of each intervention per target. Keep paired outcomes separate."""
    yield row["koi_disposition"], a, float(row["koi_period"])
    rng = np.random.default_rng(SEED + int(row["kepid"]))
    noise = a.copy()
    for q in np.unique(a[4]):
        idx = np.flatnonzero(a[4] == q)
        # Resample residuals in ~1-day blocks within quarters, after winsorising deep events.
        src = idx[
            (
                rng.integers(len(idx), size=(len(idx) // 48 + 1, 1)) + np.arange(48)
            ).ravel()[: len(idx)]
            % len(idx)
        ]
        noise[1, idx] = 1 + np.clip(a[1, src] - 1, -4 * a[2, src], 4 * a[2, src])
        noise[2, idx] = a[2, src]
    noise[3] = noise[1]
    yield "BLOCK", noise, None
    for kind in ("PLANET", "BINARY"):
        p = batman.TransitParams()
        p.per = float(rng.uniform(1.6, 5.8))
        p.t0 = float(a[0, 0] + rng.uniform(0, p.per))
        p.rp = float(rng.uniform(0.025, 0.09)) if kind == "PLANET" else 0.28
        p.a = 4.2083 * p.per ** (2 / 3)
        p.inc = np.degrees(np.arccos(rng.uniform(0, 0.92) / p.a))
        p.limb_dark, p.u, p.ecc, p.w = "quadratic", [0.38, 0.24], 0.0, 90.0
        kwargs = dict(exp_time=0.0204336, supersample_factor=11)
        y = batman.TransitModel(p, a[0], **kwargs).light_curve(p)
        if kind == "BINARY":
            p.fp, p.t_secondary = 0.03, p.t0 + 0.5 * p.per
            secondary = batman.TransitModel(
                p, a[0], transittype="secondary", **kwargs
            ).light_curve(p)
            y = 1 - 0.12 * (1 - y + 1 + p.fp - secondary) / (1 + p.fp)
        data = noise.copy()
        data[1] *= y
        data[3] = data[1]
        yield kind, data, p.per


def baseline(a):
    train = a[4] <= 11
    t, y, e = a[:3, train]
    bls = BoxLeastSquares(t, y, dy=e)
    r = bls.power(np.geomspace(1.2, 7, 28000), [0.06, 0.10, 0.14, 0.18], oversample=5)
    i = np.argmax(r.power)
    local = bls.power(
        np.linspace(r.period[i] * 0.9998, r.period[i] * 1.0002, 101),
        [r.duration[i]],
        oversample=15,
    )
    j = np.argmax(local.power)
    p, d, epoch = local.period[j], local.duration[j], local.transit_time[j]
    # Fixed prediction on late data. No choice of peak, duration, sign or phase here.
    flags = []
    tests = {}
    for key, mask in (("early", train), ("late", ~train)):
        t, y, e = a[:3, mask]
        phase = abs((t - epoch + 0.5 * p) % p - 0.5 * p)
        center = phase < d / 2
        side = (phase > d) & (phase < 2 * d)
        n = len(np.unique(np.rint((t[center] - epoch) / p)))
        if not center.any() or not side.any():
            flags.append(key + " no coverage")
            continue
        depth = np.median(y[side]) - np.mean(y[center])
        err = np.sqrt(
            np.sum(e[center] ** 2) / center.sum() ** 2
            + 1.57 * np.sum(e[side] ** 2) / side.sum() ** 2
        )
        tests[key] = dict(
            events=n, snr=float(depth / err), depth_ppm=float(depth * 1e6)
        )
        if n < 5 or depth / err < (9 if key == "early" else 5):
            flags.append(key + " weak")
    return dict(
        period=float(p), hours=float(d * 24), epoch=float(epoch), flags=flags, **tests
    )


def evaluate(cache, offline=False, detector=baseline):
    cache.mkdir(parents=True, exist_ok=True)
    raw = (ROOT / "controls.json").read_bytes()
    rows = []
    for row in json.loads(raw)["controls"]:
        a = read(row, cache, offline)
        for kind, data, truth in cases(row, a):
            result = detector(data)
            passed = not result["flags"]
            rows.append(
                dict(
                    kic=row["kepid"],
                    kind=kind,
                    truth_days=truth,
                    passed=passed,
                    recovered=bool(
                        passed and abs(result["period"] / truth - 1) < TOLERANCE
                    )
                    if truth
                    else None,
                    measurement=result,
                )
            )
    summary = {}
    for kind in sorted({r["kind"] for r in rows}):
        group = [r for r in rows if r["kind"] == kind]
        n = len(group)
        positive = kind in ("CONFIRMED", "PLANET")
        metric = "recovered" if positive else "passed"
        hits = sum(r[metric] for r in group)
        ci = binomtest(hits, n).proportion_ci(method="wilson")
        summary[kind] = dict(n=n, metric=metric, hits=hits, interval95=list(ci))
    return dict(
        manifest=sha(raw),
        implementation=sha(Path(__file__).read_bytes()),
        seed=SEED,
        detector=detector.__name__,
        versions=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            astropy=astropy.__version__,
            batman=batman.__version__,
        ),
        summary=summary,
        rows=rows,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, default=Path("kepler-cache"))
    cli.add_argument("--offline", action="store_true")
    opt = cli.parse_args()
    json.dump(evaluate(opt.cache, opt.offline), sys.stdout, indent=2, allow_nan=False)
    print()
