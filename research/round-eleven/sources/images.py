"""Locate repeatable changes in original, native cadence TESS target pixels."""

import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from collect import filehash, load, require, write
from cones import cone


def patch(data, point=None):
    # Fit a local positive circular Gaussian with a tilted sky.
    # This diagnostic does not provide precision spacecraft PRF astrometry.
    z = data - np.median(data)
    if point is None:
        y, x = np.unravel_index(np.argmax(gaussian_filter(z, 0.65)), z.shape)
    else:
        x, y = point
    j, i = np.indices(z.shape)
    m = (abs(j - y) <= 2.5) & (abs(i - x) <= 2.5)
    u, v = i[m] - x, j[m] - y
    values = z[m] / max(1.0e-12, z[m].max())

    def residual(pars):
        a, b, s, h, c, d, e = pars
        return (
            h * np.exp(-0.5 * ((u - a) ** 2 + (v - b) ** 2) / s**2)
            + c
            + d * u
            + e * v
            - values
        )

    fit = least_squares(
        residual,
        [0, 0, 0.72, 1, 0, 0, 0],
        bounds=(
            [-1.4, -1.4, 0.32, 0, -np.inf, -np.inf, -np.inf],
            [1.4, 1.4, 1.9, np.inf, np.inf, np.inf, np.inf],
        ),
    )
    a, b, _s, h = fit.x[:4]
    return (
        np.array([x + a, y + b]),
        float(h / np.sqrt(np.mean(fit.fun**2) + 1e-10)),
        bool(
            fit.success
            and not fit.active_mask[:4].any()
            and min(x + a, y + b, z.shape[1] - 1 - x - a, z.shape[0] - 1 - y - b) >= 1.5
        ),
    )


def events(t, frames, clock):
    p, h, w = clock
    n = np.rint((t - h) / p)
    z = (t - h - n * p) / w
    diffs = []
    reference = []
    cycles = []
    for j in np.unique(n):
        here = n == j
        windows = [
            here & m
            for m in (abs(z) < 0.35, (z < -0.65) & (z > -1.25), (z > 0.65) & (z < 1.25))
        ]
        if any(m.sum() < max(5, 0.3 * w * 720) for m in windows):
            continue
        on, b, c = [np.median(frames[m], axis=0) for m in windows]
        off = (b + c) / 2
        diff = off - on
        diffs.append(diff - np.median(diff))
        reference.append(off)
        cycles.append(j)
    return np.asarray(diffs), np.asarray(reference), np.asarray(cycles, dtype=int)


def offset(w, pos, base):
    # Local tangent-plane differences, east and north in arcseconds.
    alpha, delta = w.all_pix2world(*pos, 0)
    return (
        np.array(
            [
                ((alpha - base[0] + 180) % 360 - 180) * np.cos(np.deg2rad(base[1])),
                delta - base[1],
            ]
        )
        * 3600
    )


def gaia(viz, r, year):
    # VizieR _r need not be a separation at the epoch of the TESS observation.
    sources = []
    for a in viz["I/355/gaiadr3"]:
        ra, dec = float(a["RA_ICRS"]), float(a["DE_ICRS"])
        if not a["Gmag"]:
            continue
        pm = [float(a[k] or 0) for k in ["pmRA", "pmDE"]]
        x = (ra - r["ra"]) * 3600 * np.cos(np.deg2rad(r["dec"]))
        y = (dec - r["dec"]) * 3600
        shift = np.array(pm) / 1000
        vec = np.array([x, y])
        sources.append(
            (
                float(np.linalg.norm(vec - 16 * shift)),
                vec + (year - 2016) * shift,
                float(a["Gmag"]),
                a["Source"],
            )
        )
    return sorted(sources, key=lambda s: s[0])


def measure(path, r, viz, packet=None):
    with fits.open(path, memmap=True) as doc:
        d = doc[1].data
        w = WCS(doc[2].header)
        mask = (doc[2].data & 2) != 0
        t = d["TIME"]
        good = (
            (d["QUALITY"] == 0)
            & np.isfinite(t)
            & np.isfinite(d["FLUX"]).all(axis=(1, 2))
        )
        t = t[good].astype(float)
        images = d["FLUX"][good].astype(float)
        require(len(t) > 1000 and mask.any(), "too few pixels")
        ga = gaia(viz, r, 2000 + (2457000 + np.mean(t) - 2451545) / 365.25)
        require(ga[0][0] < 3, "unmatched Gaia target")
        base = r["ra"], r["dec"]
        header = doc[2].header.tostring()
        delta, refs, cycles = events(t, images, r["clock"])
    if packet is not None:
        with packet.open("xb") as handle:
            np.savez_compressed(
                handle,
                header=header,
                base=base,
                mask=mask,
                delta=delta,
                refs=refs,
                cycles=cycles,
                positions=np.array([g[1] for g in ga]),
                mags=[g[2] for g in ga],
            )
    return localize(
        w,
        base,
        mask,
        delta,
        refs,
        cycles,
        np.array([g[1] for g in ga]),
        np.array([g[2] for g in ga]),
    )


def localize(w, base, mask, delta, refs, cycles, positions, mags):
    nominal = w.all_world2pix(*base, 0)
    target = positions[0]
    if len(delta) < 3:
        return {"events": len(delta)}
    avg = np.median(delta, axis=0)
    reference = np.median(refs, axis=0)
    center, contrast, fit = patch(avg)
    light, _, check = patch(reference, nominal)
    loc = offset(w, center, base) - target
    ref = offset(w, light, base) - target
    halves = []
    for ix in (0, 1):
        take = cycles % 2 == ix
        if take.sum() < 2:
            continue
        pos, _, _ = patch(np.median(delta[take], axis=0))
        halves.append(offset(w, pos, base) - target)
    sep = np.linalg.norm(positions[1:] - target, axis=1)
    nearby = sep[(sep < 21) & (mags[1:] - mags[0] < 5)]
    ratio = delta[:, mask].sum(1) / refs[:, mask].sum(1)
    return {
        "events": len(delta),
        "positive": int(sum(ratio > 0)),
        "ppm": round(np.median(ratio) * 1e6),
        "east": round(loc[0], 2),
        "north": round(loc[1], 2),
        "target_arcsec": round(np.linalg.norm(loc), 2),
        "light_arcsec": round(np.linalg.norm(loc - ref), 2),
        "fit_ok": fit,
        "ref_ok": check,
        "contrast": round(contrast, 2),
        "split_arcsec": round(np.linalg.norm(halves[1] - halves[0]), 2)
        if len(halves) == 2
        else None,
        "close": len(nearby),
        "closest_arcsec": round(float(np.min(sep)), 2),
    }


def run(root, packet=None):
    receipts = load(root / "pixels.json")
    results = {}
    for r in load(root / "targets.json"):
        data = cone(root, r)
        rows = []
        for name in r["names"]:
            path = root / "pixels" / name
            require(receipts[name] == filehash(path), "changed image")
            dest = packet / f"{r['code']}-{len(rows)}.npz" if packet else None
            rows.append(measure(path, r, data["viz"], dest))
        results[r["code"]] = rows
        print(
            r["code"],
            [
                (
                    v.get("east"),
                    v.get("north"),
                    v.get("split_arcsec"),
                    v.get("contrast"),
                    v.get("ppm"),
                )
                for v in rows
            ],
            flush=True,
        )
    write(root / "locations.json", results)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
