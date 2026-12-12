"""One-night motion search on astrometrically calibrated IRSA ZTF images."""

import csv
import json
from itertools import combinations
from urllib.parse import quote, urlencode

import numpy as np
from astropy.coordinates import Angle
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

IRSA = "https://irsa.ipac.caltech.edu/ibe"
SETTINGS = {
    "peak_sigma": 5.5,
    "stationary_arcsec": 1.5,
    "speed_range": [8, 150],
    "max_rms": 0.85,
    "jpl_arcsec": 5,
    "jpl_rate_tolerance": 6,
}
DEMO = {"ra": 170.39, "dec": 5.08, "date": "2021-03-05", "size": 0.44}


def query(params, days=1):
    day = Time(params["date"], format="iso", scale="utc").jd
    args = {
        "POS": f"{params['ra']},{params['dec']}",
        "WHERE": f"obsjd between {day} and {day + days} and infobits=0",
        "ct": "csv",
    }
    return f"{IRSA}/search/ztf/products/sci?" + urlencode(args, quote_via=quote)


def nights(path):
    groups = {}
    with path.open() as f:
        for r in csv.DictReader(f):
            groups.setdefault(r["obsdate"][:10], []).append(float(r["obsjd"]))
    choices = []
    for date, epochs in groups.items():
        ts = sorted(epochs)
        if len(ts) > 8:
            ts = [ts[i] for i in np.linspace(0, len(ts) - 1, 8).astype(int)]
        if (ts[-1] - ts[0]) * 24 >= 0.5 and any(
            min(y - x, z - y) * 24 > 0.15 for x, y, z in combinations(ts, 3)
        ):
            choices.append((ts[-1] - ts[0], date))
    return [d for _, d in sorted(choices, reverse=True)]


def images(path, params):
    with path.open() as f:
        rows = sorted(
            (r for r in csv.DictReader(f) if r["obsdate"][:10] == params["date"]),
            key=lambda r: float(r["obsjd"]),
        )
    if len(rows) > 8:
        rows = [rows[i] for i in np.linspace(0, len(rows) - 1, 8).astype(int)]
    if len(rows) < 3:
        raise ValueError(
            "Need at least three ZTF exposures. Try another UTC date or field."
        )
    for r in rows:
        day = r["filefracday"]
        fname = f"ztf_{day}_{int(r['field']):06d}_{r['filtercode']}_c{int(r['ccdid']):02d}_o_q{r['qid']}_sciimg.fits"
        yield f"{IRSA}/data/ztf/products/sci/{day[:4]}/{day[4:8]}/{day[8:]}/{fname}?center={params['ra']},{params['dec']}&size={params['size']}"


def jpl(params, jd):
    with np.errstate(invalid="ignore"):
        ra = Angle(params["ra"], unit="deg").to_string(
            unit="hourangle", sep="-", pad=True, precision=2
        )
        dec = Angle(params["dec"], unit="deg").to_string(sep="-", pad=True, precision=2)
    if dec.startswith("-"):
        dec = "M" + dec[1:]
    width = round(params["size"] * 0.71 + 0.05, 2)
    return (
        f"https://ssd-api.jpl.nasa.gov/sb_ident.api?mpc-code=I41&obs-time={jd:.6f}"
        f"&fov-ra-center={ra}&fov-dec-center={dec}&fov-ra-hwidth={width}&fov-dec-hwidth={width}"
        "&two-pass=true&suppress-first-pass=true&req-elem=false"
    )


def midtime(h):
    return h["OBSJD"] + h["EXPTIME"] / 172800.0


def detections(path, params):
    with fits.open(path, memmap=False) as hdus:
        h = hdus[0].header
        if "ZTF" not in h["OBSERVER"] or "Palomar" not in h["OBSERVAT"]:
            raise ValueError("Not a ZTF exposure")
        im = hdus[0].data.astype(float)
    wcs = WCS(h)
    jd = midtime(h)
    if Time(jd, format="jd").isot[:10] != params["date"]:
        raise ValueError("Wrong observation date")
    im[~np.isfinite(im)] = np.nanmedian(im)
    smooth = gaussian_filter(im, 1.1) - gaussian_filter(im, 7)
    noise = 1.4826 * np.median(abs(smooth - np.median(smooth)))
    if not np.isfinite(noise) or noise <= 0:
        raise ValueError("No measurable image background")
    ys, xs = np.where(
        (smooth == maximum_filter(smooth, 7))
        & (smooth > SETTINGS["peak_sigma"] * noise)
    )
    xy = []
    grid = np.arange(-4, 5)
    for x, y in zip(xs, ys):
        if x < 12 or x >= im.shape[1] - 12 or y < 12 or y >= im.shape[0] - 12:
            continue
        crop = im[y - 4 : y + 5, x - 4 : x + 5]
        weights = np.maximum(crop - np.median(crop), 0)
        total = weights.sum()
        if total <= 0 or weights.max() > 0.45 * total or crop.max() > 50000:
            continue
        dx, dy = (
            np.sum(weights, axis=0) @ grid / total,
            np.sum(weights, axis=1) @ grid / total,
        )
        if np.hypot(dx, dy) > 1.5:
            continue
        xy.append((x + dx, y + dy, smooth[y, x] / noise))
    if not xy or len(xy) > 12000:
        raise ValueError("Unusable star count in frame")
    x, y, snr = np.array(xy).T
    ra, dec = wcs.pixel_to_world_values(x, y)
    # Gnomonic (TAN) tangent-plane projection around the field center.
    a0, d0 = np.radians(params["ra"]), np.radians(params["dec"])
    a, d = np.radians(ra), np.radians(dec)
    da = a - a0
    sin_d, cos_d = np.sin(d), np.cos(d)
    sin_d0, cos_d0 = np.sin(d0), np.cos(d0)
    denom = sin_d0 * sin_d + cos_d0 * cos_d * np.cos(da)
    scale = 206264.80624709636 / denom
    east = cos_d * np.sin(da) * scale
    north = (cos_d0 * sin_d - sin_d0 * cos_d * np.cos(da)) * scale
    return {
        "jd": jd,
        "band": h["FILTER"],
        "points": np.column_stack([east, north, ra, dec, x, y, snr]),
        "im": im,
    }


def known(path):
    doc = json.loads(path.read_text())
    if doc["signature"]["version"] != "1.1" or doc["summary"]["mpc-code"] != "I41":
        raise ValueError("Unexpected JPL response")
    rows = doc.get("data_second_pass", [])
    if len(rows) != int(doc["n_second_pass"]):
        raise ValueError("Incomplete JPL response")
    return [(r[0], np.array([float(r[i]) for i in [3, 4, 7, 8]])) for r in rows]


def thumbnail(frame, x, y):
    x, y = round(x), round(y)
    a = frame["im"][y - 10 : y + 11, x - 10 : x + 11]
    med = np.median(a)
    scale = max(np.percentile(a, 99) - med, 1)
    return np.rint(np.sqrt(np.clip((a - med) / scale, 0, 1)) * 255).astype(int).tolist()


def analyze(paths, params):
    frames = [
        detections(paths[name], params)
        for name in sorted(paths)
        if name.startswith("image")
    ]
    times = np.array([f["jd"] for f in frames])
    if len(times) < 3 or np.any(np.diff(times) <= 0) or np.ptp(times) * 24 < 0.5:
        raise ValueError("Need distinct exposures spanning at least 30 minutes")
    reference = times[(len(times) - 1) // 2]
    hours = (times - reference) * 24
    ids = known(paths["jpl"])
    if (
        abs(
            float(json.loads(paths["jpl"].read_text())["summary"]["obs-time"])
            - reference
        )
        > 1e-6
    ):
        raise ValueError("JPL epoch mismatch")
    trees = [cKDTree(f["points"][:, :2]) for f in frames]
    moving = []
    for t, f in zip(hours, frames):
        pts = f["points"]
        mask = np.ones(len(pts), bool)
        for other, tree in zip(hours, trees):
            if abs(t - other) >= 0.25 - 1e-6:
                mask &= tree.query(pts[:, :2])[0] > SETTINGS["stationary_arcsec"]
        moving.append(pts[mask])
    trees = [cKDTree(p[:, :2]) for p in moving]
    fits_by_ids = {}
    lo, hi = SETTINGS["speed_range"]
    for i, j in combinations(range(len(frames)), 2):
        span = hours[j] - hours[i]
        if span < 0.5:
            continue
        for a, point in enumerate(moving[i]):
            for b in trees[j].query_ball_point(point[:2], hi * span):
                velocity = (moving[j][b, :2] - point[:2]) / span
                if np.linalg.norm(velocity) < lo:
                    continue
                loc = point[:2] + (hours - hours[i])[:, None] * velocity
                hits = []
                for k, tree in enumerate(trees):
                    dist, index = tree.query(loc[k])
                    if dist < 1.8:
                        hits.append((k, int(index)))
                if len(hits) < 3:
                    continue
                t = hours[[k for k, _ in hits]]
                if not any(min(y - x, z - y) > 0.15 for x, y, z in combinations(t, 3)):
                    continue
                xy = np.array([moving[k][m, :2] for k, m in hits])
                v, pos = np.polyfit(t, xy, 1)
                rms = np.sqrt(np.mean(np.sum((xy - pos - t[:, None] * v) ** 2, axis=1)))
                if rms > SETTINGS["max_rms"] or not lo <= np.linalg.norm(v) <= hi:
                    continue
                fits_by_ids[tuple(hits)] = (rms, v, pos)
    tracks = []
    used = set()
    for hits, (rms, v, pos) in sorted(
        fits_by_ids.items(), key=lambda pair: (-len(pair[0]), pair[1][0])
    ):
        if used.intersection(hits):
            continue
        used.update(hits)
        candidates = []
        for name, pred in ids:
            dr, dv = np.linalg.norm(pred[:2] - pos), np.linalg.norm(pred[2:] - v)
            if dr <= SETTINGS["jpl_arcsec"] and dv <= SETTINGS["jpl_rate_tolerance"]:
                candidates.append(
                    {
                        "name": name,
                        "arcsec": round(float(dr), 3),
                        "rate_delta": round(float(dv), 3),
                    }
                )
        candidates.sort(key=lambda c: (c["arcsec"], c["rate_delta"]))
        obs = []
        for k, m in hits:
            _, _, ra, dec, x, y, snr = moving[k][m]
            obs.append(
                {
                    "frame": k,
                    "utc": Time(times[k], format="jd").isot,
                    "ra": round(float(ra), 7),
                    "dec": round(float(dec), 7),
                    "x": round(float(x), 3),
                    "y": round(float(y), 3),
                    "peak": round(float(snr), 2),
                    "stamp": thumbnail(frames[k], x, y),
                }
            )
        tracks.append(
            {
                "observations": obs,
                "east": round(float(v[0]), 3),
                "north": round(float(v[1]), 3),
                "rms": round(float(rms), 3),
                "matches": candidates,
            }
        )
    tracks.sort(key=lambda t: (bool(t["matches"]), -len(t["observations"]), t["rms"]))
    unid = sum(not t["matches"] for t in tracks)
    return {
        "title": f"ZTF {params['date']}",
        "kind": "Motion",
        "status": "Needs review"
        if unid
        else ("Catalog overlap" if tracks else "No tracks"),
        "ra": params["ra"],
        "dec": params["dec"],
        "tracks": tracks,
        "unmatched": unid,
        "reference_jd": float(reference),
        "jpl_objects": len(ids),
        "settings": SETTINGS,
        "score": unid,
        "frames": [
            {
                "jd": f["jd"],
                "band": f["band"],
                "sources": len(f["points"]),
                "moving": len(m),
            }
            for f, m in zip(frames, moving)
        ],
    }
