"""Post-selection diagnostic on the private, fixed day of extended Kepler flags."""

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / d) for d in ("station", "engine")]
import transit
import vetting


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(valid, what):
    if not valid:
        raise ValueError(what)


def masked(x, p, h, w):
    """Select on early intervening data only. Keep missing comparisons missing."""
    outside = abs((x[0] - h + p / 2) % p - p / 2) > 1.25 * w
    early = x[4] <= 11
    a, b = x[:, early & outside], x[:, ~early & outside]
    candidates = []
    for n in range(2, int(p / 0.45) + 1):
        q = p / n
        width = min(w, 0.19 * q)
        trial = vetting.depths(a, q, width, h, True)
        if trial:
            candidates.append((trial["snr"], -n, trial))
    if not candidates:
        return None
    _, neg_n, train = max(candidates)
    n = -neg_n
    q = p / n
    width = min(w, 0.19 * q)
    late, plus, minus = [
        vetting.depths(b, q, width, h + phase * q, True) for phase in (0, 0.25, -0.25)
    ]

    def extract(r):
        if r is None:
            return None
        return [r["events"], r["snr"], r["psf_ppm"] > 0 and r["sap_ppm"] > 0]

    return {
        "divisor": n,
        "train": extract(train),
        "late": extract(late),
        "controls": [r["snr"] if r else None for r in (plus, minus)],
    }


def local_windows(t, good, center, width):
    phase = (t - center) / width
    return [
        good & (phase > lo) & (phase < hi)
        for lo, hi in ((-2.5, -0.85), (0.85, 2.5), (-0.5, 0.5))
    ]


def deficit(y, masks):
    a, b, c = masks
    base = (y[a].mean(axis=0) + y[b].mean(axis=0)) / 2
    return base, base - y[c].mean(axis=0)


def aperture(file, pixel, k, event, width):
    # Same integration times. QUALITY and SAP_QUALITY can differ.
    with fits.open(file, memmap=False) as doc:
        hd = doc[0].header
        require(
            hd["KEPLERID"] == k and hd["QUARTER"] == event["quarter"],
            "unexpected light curve",
        )
        tab = doc[1].data
        t, y, z = [
            tab[key].astype(float) for key in ("TIME", "PDCSAP_FLUX", "SAP_FLUX")
        ]
        cad = tab["CADENCENO"]
        good = (tab["SAP_QUALITY"] == 0) & np.isfinite(t + y + z)
        masks = local_windows(t, good, event["bkjd"], width)
        require(min(m.sum() for m in masks) >= 3, "sparse archived event")
        flux = [bool(deficit(f, masks)[1] > 0) for f in (y, z)]
    with fits.open(pixel, memmap=False) as doc:
        hd = doc[0].header
        require(
            hd["KEPLERID"] == k and hd["QUARTER"] == event["quarter"],
            "unexpected pixels",
        )
        tab = doc[1].data
        require(np.array_equal(cad, tab["CADENCENO"]), "cadence order")
        a = tab["FLUX"].astype(float)
        chosen = ((doc[2].data & 2) > 0) & np.isfinite(
            a[np.logical_or.reduce(masks)]
        ).all(axis=0)
        require(chosen.sum() >= 2, "no common aperture")
        base, dip = deficit(a[:, chosen], masks)
        cosine = (base @ dip) / (np.linalg.norm(base) * np.linalg.norm(dip))
        return {"pdc": flux[0], "sap": flux[1], "pixel_cosine": round(float(cosine), 3)}


def detail(root, row, x, sources):
    k = row["kic"]
    e = row["ext"]
    p, h, w = e["period"], e["epoch"], e["hours"] / 24
    files = {
        fits.getheader(f)["QUARTER"]: f
        for f in (root / "standard").glob(f"kplr{k:09d}-*_llc.fits")
    }
    checks = []
    for event in e["events"]:
        f = files.get(event["quarter"])
        if not f:
            continue
        px = root / "pixels" / f.name.replace("_llc.fits", "_lpd-targ.fits.gz")
        for path in (f, px):
            sources[str(path.relative_to(root))] = sha(path)
        checks.append(aperture(f, px, k, event, w))
    # Descriptive comparison against shifted placements in the same quarter.
    ranks = []
    for event in e["events"]:
        t, y = x[:2, x[4] == event["quarter"]]
        center = event["bkjd"]

        def estimate(mid, t=t, y=y):
            masks = local_windows(t, True, mid, w)
            if min(m.sum() for m in masks) < 2 or masks[-1].sum() < 3:
                return np.nan
            baseline, depth = deficit(y, masks)
            return depth / baseline

        observed = estimate(center)
        controls = np.array(
            [
                estimate(mid)
                for mid in np.arange(t[0], t[-1], 0.5 * w)
                if abs(mid - center) > 3 * w
            ]
        )
        controls = controls[np.isfinite(controls)]
        require(len(controls) > 0 and np.isfinite(observed), "unmeasurable quarter")
        ranks.append([int((controls >= observed).sum()), len(controls)])
    outside = abs((x[0] - h + p / 2) % p - p / 2) > 1.5 * w
    freq = np.arange(0.02, 4.0, 0.0001)
    power = LombScargle(x[0, outside], x[1, outside]).power(freq, method="fast")
    return {
        "observed": checks,
        "placements": ranks,
        "max_power": round(float(power.max()), 4),
    }


def remeasure(root, row, eb, sources):
    ext = row["ext"]
    f = root / "fits" / (row["ident"] + ".fits")
    require(
        f.stat().st_size == row["size"] and sha(f) == row["sha256"], "wrong exposure"
    )
    k = row["kic"]
    p, h, w = ext["period"], ext["epoch"], ext["hours"] / 24
    with fits.open(f, memmap=False) as hd:
        require(
            hd[0].header["KEPLERID"] == k and hd[1].name == "LIGHTCURVE_STITCHED",
            "target mismatch",
        )
        data = hd[1].data
        require(
            transit.events(transit.series(data, "observed"), p, w, h) == ext["events"],
            "different events",
        )
        state = vetting.assess(data, p, ext["hours"], h)["state"]
        x = vetting.samples(data)
    x = x[:, np.argsort(x[0])]
    result = masked(x, p, h, w)

    def compatible(period):
        n = round(p / period)
        return n >= 2 and abs(p / (n * period) - 1) <= 0.0001

    known = any(compatible(q) for q in eb.get(k, []))
    false_positive = any(
        z["same_star"]
        and z["disposition"] == "FALSE POSITIVE"
        and compatible(z["period"])
        for z in ext["aliases"]
    )
    out = {
        "eb": known,
        "koi": false_positive,
        "vetting": state,
        "intervening": result,
        "early": ext["training"]["n"],
        "late": ext["holdout"]["n"],
    }
    if (
        result
        and result["late"]
        and result["late"][1] < 3
        and not known
        and not false_positive
    ):
        out["follow"] = detail(root, row, x, sources)
    return out


def replay(root):
    require(
        sha(root / "sample.json")
        == "6fb13b5dd8b90385fdc681eca8c222044297095708a51bdde8db440aa37d2c97",
        "wrong roster",
    )
    require(
        sha(root / "kebc")
        == "c255a181bfb0674a38331b67479c7779f1ef090ac81e5782cae117f688f3f12a",
        "catalogue changed",
    )
    eb = {}
    with (root / "kebc").open() as stream:
        for r in csv.reader(stream):
            if r and r[0].isdigit():
                eb.setdefault(int(r[0]), []).append(float(r[1]))
    rows = json.loads((root / "sample.json").read_bytes())
    sources = {}
    # Avoid publication in observation or KIC order.
    output = [
        remeasure(root, r, eb, sources) for r in sorted(rows, key=lambda r: r["sha256"])
    ]
    stamp = hashlib.sha256(json.dumps(sources, sort_keys=True).encode()).hexdigest()
    return {"rows": output, "archive_files": len(sources), "archive_hash": stamp}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(replay(args.directory), sort_keys=True, indent=1, allow_nan=False))
