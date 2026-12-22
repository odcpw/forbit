"""Read archival TESS cutouts and estimate the light in two measured peaks."""

import itertools
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path
from urllib.parse import parse_qs, urlparse
from zipfile import ZipFile

import numpy as np
from astropy.io import fits
from scipy.ndimage import maximum_filter

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "separation"), str(HERE.parents[1] / "station")]
import challenge as c
import cutouts
import transfer

require = c.require
N = 320
PIXELS = np.indices((9, 9))[::-1].reshape(2, -1).T


def exposure(root, key):
    """Use the native time grid, errors, and calibrated e-/s. Never write a file."""
    raw = cutouts.read_digest(root / "raw" / key)
    with ZipFile(BytesIO(raw)) as z:
        (member,) = z.infolist()
        require(member.file_size <= 25_000_000, "large stamp")
        data = z.read(member)
    with fits.open(BytesIO(data), memmap=False) as hd:
        sector = int(hd[0].header["SECTOR"])
        header, a = hd[1].header, hd[1].data
        require(sector in (15, 26), "wrong sector")
        dt = float(header["TIMEDEL"])
        require(abs(dt * 48 - 1) < 1e-4, "wrong cadence")
        require(header["TUNIT5"] == header["TUNIT6"] == "e-/s", "units")
        t = a["TIME"].astype(float)
        cube, error = [a[k].astype(float) for k in ("FLUX", "FLUX_ERR")]
        keep = (a["QUALITY"] == 0) & np.isfinite(t)
        keep &= np.all(
            np.isfinite(cube) & np.isfinite(error) & (error > 0), axis=(1, 2)
        )
        require(cube.shape[1:] == (9, 9) and keep.sum() >= 850, "too few samples")
        t = t[keep]
        require(np.all(np.diff(t) > 0), "nonmonotone times")
        return t - t[0], cube[keep], error[keep], dt, sector


def scene(image, errors):
    """Assign measured excess with a soft partition between all local peaks."""
    image, errors = image.round(6), errors.round(6)
    floor = np.quantile(image, 0.2)
    peaks = np.argwhere(
        (image == maximum_filter(image, size=3)) & (image > floor + 8 * errors)
    )[:, ::-1]
    if len(peaks) < 2:
        return None
    center = np.linalg.norm(peaks - 4, axis=1)
    a = int(center.argmin())
    distance = np.linalg.norm(peaks - peaks[a], axis=1)
    distance[a] = np.inf
    b = int(distance.argmin())
    if center[a] >= 2.9 or distance[b] >= 4.01:
        return None
    light = np.maximum(image.ravel() - floor, 0)
    height = image[peaks[:, 1], peaks[:, 0]] - floor
    radii = np.sum((PIXELS[:, None, :] - peaks) ** 2, axis=2)
    share = np.exp(-0.5 * radii / 0.8**2) * height
    flux = (
        share[:, [a, b]] / (share.sum(axis=1, keepdims=True) + np.median(errors) * 3)
    ) * light[:, None]
    xy = flux.T @ PIXELS / flux.sum(axis=0)[:, None]
    if np.linalg.norm(xy[0] - xy[1]) < 0.5:
        return None
    return xy, flux


def xyz(url):
    q = parse_qs(urlparse(url).query)
    ra, dec = np.radians([float(q[k][0]) for k in ("ra", "dec")])
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def select(urls, previous, measure):
    frozen = (HERE.parent / "separation/seals.sha256").read_text().splitlines()
    require(
        c.base.digest(previous) + " transfer-roster" in frozen,
        "changed previous roster",
    )
    earlier = np.array([xyz(urls[k]) for k in json.loads(previous)])
    limit = np.cos(np.radians(300 / 3600))
    possible = [
        k
        for k, v in sorted(urls.items())
        if v.endswith(("=15", "=26")) and np.max(earlier @ xyz(v)) <= limit
    ]
    kept, vectors = [], []
    with ThreadPoolExecutor(4) as pool:
        for key, ok in zip(possible, pool.map(measure, possible), strict=True):
            direction = xyz(urls[key])
            if not ok or (vectors and np.max(np.array(vectors) @ direction) > limit):
                continue
            kept.append(key)
            vectors.append(direction)
            if len(kept) == N:
                return kept
    raise ValueError(f"only {len(kept)} qualifying fields")


def old_roster(root, urls):
    # Preserve the sector 14 time cut, angular isolation and eligibility.
    limit = np.cos(np.radians(240 / 3600))
    vectors, kept = [], []

    def good(key):
        try:
            grid, _, _ = transfer.background(root, key)
        except ValueError:
            return False
        return np.count_nonzero(grid < 27 * 48) >= 900

    with ThreadPoolExecutor(4) as pool:
        keys = iter(sorted(urls))
        while len(kept) < transfer.N:
            # Bound work ahead even when the aperture list is much larger.
            batch = list(itertools.islice(keys, 40))
            require(batch, "incomplete sector 14 roster")
            for key, ok in zip(batch, pool.map(good, batch), strict=True):
                direction = xyz(urls[key])
                if not ok or (
                    vectors and np.max(np.array(vectors) @ direction) > limit
                ):
                    continue
                vectors.append(direction)
                kept.append(key)
                if len(kept) == transfer.N:
                    break
    return (json.dumps(kept) + "\n").encode()


def native(root):
    manifests, invalid = cutouts.inputs(root)
    require(not invalid, "invalid watch manifests")
    urls, earlier = {}, {}
    for report in (root / "station/watch").glob("*.json"):
        doc = json.loads(report.read_bytes())
        stamp = doc["created"]
        for label in ("cut0014", "cut0015", "cut0026"):
            key = doc["inputs"].get(label, {}).get("sha256")
            if key not in manifests or stamp >= "2026-12-22T15:30:00":
                continue
            urls[key] = manifests[key]["url"]
            if label == "cut0014" and stamp < "2026-12-19T18:37:00":
                earlier[key] = urls[key]

    def eligible(key):
        try:
            _, y, e, _, _ = exposure(root, key)
        except ValueError:
            return False
        return scene(np.median(y, 0), np.median(e, 0)) is not None

    keys = select(urls, old_roster(root, earlier), eligible)
    return (json.dumps(keys) + "\n").encode()


if __name__ == "__main__":
    print(c.base.digest(native(Path(sys.argv[1]))), "roster")
