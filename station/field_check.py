"""Exploratory remeasurement on archived TESS images, outside search and outreach."""

import hashlib
from io import BytesIO
from zipfile import ZipFile

from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import median_filter


def images(lead, sector, path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != path.name:
        raise ValueError("Changed cutout")
    with ZipFile(BytesIO(raw)) as z:
        files = [x for x in z.infolist() if x.filename.lower().endswith(".fits")]
        if len(files) != 1 or files[0].file_size > 96 * 1024**2:
            raise ValueError("Ambiguous cutout")
        with fits.open(BytesIO(z.read(files[0]))) as h:
            if h[0].header["SECTOR"] != sector:
                raise ValueError("Wrong sector")
            x, y = map(
                float, WCS(h[2].header).world_to_pixel_values(lead["ra"], lead["dec"])
            )
            d = h[1].data
            if not (2 < x < 6 and 2 < y < 6 and d["FLUX"].shape[1:] == (9, 9)):
                raise ValueError("Wrong field")
            good = (
                (d["QUALITY"] == 0)
                & np.isfinite(d["TIME"])
                & np.isfinite(d["FLUX"]).all(axis=(1, 2))
            )
            t = d["TIME"][good].astype(float)
            pixels = d["FLUX"][good].astype(float)
    if len(t) < 100 or np.any(np.diff(t) <= 0):
        raise ValueError("Insufficient clean exposures")
    yy, xx = np.indices((9, 9))
    r = np.hypot(xx - x, yy - y)
    pixels -= np.median(pixels[:, r > 3], axis=1)[:, None, None]
    aperture = pixels[:, r <= 1.5].sum(axis=1)
    base = median_filter(
        aperture, min(1001, round(1.7 / np.median(np.diff(t))) | 1), mode="nearest"
    )
    good = (aperture > 0) & (base > 0)
    if good.sum() < 100:
        raise ValueError("No stable aperture")
    return t[good], aperture[good] / base[good], pixels[good], r


def box(t, y, periods):
    fit = BoxLeastSquares(t, y).power(periods, [0.045, 0.075, 0.11, 0.15], oversample=7)
    j = int(np.argmax(fit.power))
    return [float(x[j]) for x in (fit.period, fit.transit_time, fit.duration)]


def measure(data, model=None):
    t, y, pixels, r = data
    # Use the same independent period search for every image series.
    if model is None:
        step = max(1, round(0.018 / np.median(np.diff(t))))
        n = len(t) // step * step
        a, b = [v[:n].reshape(-1, step).mean(axis=1) for v in (t, y)]
        model = box(a, b, np.geomspace(0.5, 7, 14000))
    p, e, d = model
    k = np.rint((t - e) / p)
    x = (t - e - k * p) / d
    windows = []
    for cycle in np.unique(k[abs(x) < 0.5]):
        inside = (k == cycle) & (abs(x) < 0.5)
        left = (k == cycle) & (x < -0.85) & (x > -1.65)
        right = (k == cycle) & (x > 0.85) & (x < 1.65)
        if min(mask.sum() for mask in (inside, left, right)) < 2:
            continue

        def diff(v, left=left, right=right, inside=inside):
            return (
                np.median(v[left], axis=0) + np.median(v[right], axis=0)
            ) / 2 - np.median(v[inside], axis=0)

        windows.append((diff(y), diff(pixels)))
    result = dict(model=model, n=len(windows))
    if len(windows) < 3:
        return dict(result, state="insufficient events")
    depth = np.array([v[0] for v in windows])
    image = np.median([v[1] for v in windows], axis=0)
    # A peak separation is a blending warning, not a fitted source position.
    return dict(
        result,
        state="measured",
        ppm=round(float(1e6 * np.median(depth))),
        positive=int((depth > 0).sum()),
        peak_pixels=round(float(r.flat[image.argmax()]), 2),
    )


def review(targets, raw):
    results = []
    for name, item in targets.items():
        fits = {}
        for sector, digest in item["files"].items():
            try:
                fits[sector] = measure(images(item["lead"], int(sector), raw / digest))
            except (ValueError, OSError, KeyError) as exc:
                fits[sector] = dict(state="incomplete", error=str(exc)[:90])
        periods = [s["model"][0] for s in fits.values() if s["state"] == "measured"]
        repeat = len(periods) == len(fits) >= 3 and max(periods) / min(periods) < 1.01
        results.append(
            dict(target=name, digest=item["digest"], fits=fits, repeat=repeat)
        )
    return results


def predict(results, targets, raw):
    """Lock one three-sector prediction before looking up any other image."""
    predictions = {}
    for r in results:
        item = targets[r["target"]]
        periods = [v["model"][0] for v in r["fits"].values() if v.get("n", 0) >= 2]
        if (
            len(periods) != len(r["fits"])
            or len(periods) < 3
            or max(periods) / min(periods) >= 1.01
        ):
            continue
        available = sorted(set(item["sectors"]) - set(map(int, item["files"])))
        if not available:
            continue
        sector = available[0]
        lead = item["lead"]
        samples = []
        for sec, h in item["files"].items():
            t, y, _, _ = images(lead, int(sec), raw / h)
            # Common half-hour bins, never interpolate across data gaps.
            bins, idx = np.unique(np.floor(t * 48), return_inverse=True)
            count = np.bincount(idx)
            samples.append(
                np.array([np.bincount(idx, weights=v) / count for v in (t, y)])
            )
        t, y = np.hstack(samples)
        order = np.argsort(t)
        p = float(np.median(periods))
        freq = np.arange(0.99 / p, 1.01 / p, 0.008 / (np.ptp(t) * p))
        model = box(t[order], np.clip(y[order], 0.93, 1.07), 1 / freq[::-1])
        predictions[r["target"]] = dict(
            sector=sector, model=model, digest=r["digest"], lead=lead
        )
    return predictions


def check_extra(plan, raw):
    """Fixed windows only. Always report a failed prediction or missing data."""
    v = plan["model"]
    data = images(plan["lead"], plan["sector"], raw)
    primary = measure(data, v)
    secondary = measure(data, [v[0], v[1] + v[0] / 2, v[2]])
    return dict(primary=primary, secondary=secondary)


def prepare(folder, raw):
    """Write an initial snapshot and predictions once, before acquiring other sectors."""
    import json

    targets = json.loads((folder / "tess.json").read_bytes())
    fields = review(targets, raw)
    predictions = predict(fields, targets, raw)
    with (folder / "fields").open("x") as f:
        json.dump(fields, f, allow_nan=False)
    lock = json.dumps(predictions, sort_keys=True, allow_nan=False).encode()
    with (folder / "predictions").open("xb") as f:
        f.write(lock)
    return hashlib.sha256(lock).hexdigest()


def repeat(folder, raw, commitment):
    """Replay an existing snapshot from content-addressed files without network I/O."""
    import json

    payload = (folder / "predictions").read_bytes()
    if hashlib.sha256(payload).hexdigest() != commitment:
        raise ValueError("Predictions changed")
    targets = json.loads((folder / "tess.json").read_bytes())
    fields = review(targets, raw)
    if fields != json.loads((folder / "fields").read_bytes()):
        raise ValueError("Field measurements changed")
    plans = predict(fields, targets, raw)
    if plans != json.loads(payload):
        raise ValueError("Period or sector selection changed")
    extras = json.loads((folder / "extra").read_bytes())
    if set(extras) != set(plans):
        raise ValueError("Missing predictions")
    for key, v in plans.items():
        case = extras[key]
        if case.get("sha256") in targets[key]["files"].values():
            raise ValueError("Reused sector")
        result = check_extra(v, raw / case["sha256"])
        if any(case[name] != value for name, value in result.items()):
            raise ValueError("Result mismatch for " + key)
    return len(fields), len(plans)


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("raw", type=Path)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--prepare", action="store_true")
    mode.add_argument("--replay", metavar="PREDICTION_SHA256")
    args = p.parse_args()
    if args.prepare:
        print(prepare(args.folder, args.raw))
    else:
        print(repeat(args.folder, args.raw, args.replay))
