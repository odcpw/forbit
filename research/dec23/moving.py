"""A matched challenge on real images, with chronological forecast scoring."""

import csv, io, json
import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter
from inputs import OUT, ROOT, fields, digest, read, require

WIDTH = 256
# This module runs only in its own CLI process, never the station worker.
Y, X = np.indices((WIDTH, WIDTH))
N = 18


def data(job):
    import stack

    stack.WIDTH = WIDTH
    h, sha = job
    run = read(ROOT / "runs" / (h + ".json"))
    p = run["params"]
    paths = {}
    for key, item in run["inputs"].items():
        if key.startswith("image"):
            path = ROOT / "raw" / item["sha256"]
            require(digest(path.read_bytes()) == path.name, "image bytes")
            paths[key] = path
    images, meta = stack.read_frames(paths, p)
    order = np.argsort([r["jd"] for r in meta])
    meta = [meta[i] for i in order]
    jd = np.array([r["jd"] for r in meta])
    require(len(jd) >= 6 and np.all(np.diff(jd) > 0), "cadence")
    hours = (jd - jd[0]) * 24
    hours -= hours[-3] / 2
    raw = (OUT / (h + ".csv")).read_bytes()
    require(digest(raw) == sha, "changed stars")
    stars = []
    ca = np.cos(np.radians(p["dec"]))
    for s in csv.DictReader(io.StringIO(raw.decode())):
        dt = (jd[0] - 2457388.5) / 365.25 / 1000
        x = ((float(s["ra"]) - p["ra"] + 180) % 360 - 180) * 3600 * ca + float(
            s["pmra"] or 0
        ) * dt
        y = (float(s["dec"]) - p["dec"]) * 3600 + float(s["pmdec"] or 0) * dt
        stars.append([x + WIDTH // 2, y + WIDTH // 2, float(s["phot_g_mean_mag"])])
    stars = np.array(stars)
    seeing = np.clip(np.array([m["seeing"] or 3 for m in meta]) / 2.355, 0.85, 2.3)
    return images[order], hours, stars, seeing


def design(seed, i):
    rng = fields.c.base.rng(seed, i, "passage")
    # Approximate circular opposition rates in arcsec/hour, broad orientation.
    radius = rng.uniform(15.0, 45.0)
    speed = 147.84 / (np.sqrt(radius) * (1 + np.sqrt(radius)))
    angle = rng.uniform(-0.82, 0.82)
    rate = speed * np.array([-np.cos(angle), np.sin(angle)])
    offset = (
        rng.choice([-1, 1])
        * rng.uniform(1, 4)
        * np.array([np.sin(angle), np.cos(angle)])
    )
    return rate, offset, float(rng.uniform(24, 55)), int(rng.integers(2))


def static(img, stars, sigma):
    # Per-frame amplitudes permit different filters and transparency. A compact
    # linear system for overlapping footprints, with a weak ridge against blends.
    patch = img.copy()
    cols = []
    for x, y, _ in stars:
        if min(x, y, WIDTH - 1 - x, WIDTH - 1 - y) < 4:
            continue
        a, b = round(x), round(y)
        iy, ix = np.mgrid[
            max(0, b - 9) : min(WIDTH, b + 10), max(0, a - 9) : min(WIDTH, a + 10)
        ]
        w = np.exp(-0.5 * ((ix - x) ** 2 + (iy - y) ** 2) / sigma**2)
        cols.append((iy.ravel() * WIDTH + ix.ravel(), w.ravel()))
    if cols:
        from scipy.sparse import csc_matrix

        index, values = map(np.concatenate, zip(*cols))
        mat = csc_matrix(
            (values, index, np.r_[0, np.cumsum([len(j) for j, _ in cols])]),
            shape=(img.size, len(cols)),
        )
        flux = np.linalg.solve(
            (mat.T @ mat).toarray() + 0.01 * np.eye(len(cols)), mat.T @ img.ravel()
        )
        patch -= (mat @ np.maximum(flux, 0)).reshape(img.shape)
    return patch


def filtered(cube, stars, seeing, new):
    good = np.isfinite(cube)
    z = np.where(good, cube, 0)
    if new:
        z = np.array(
            [static(frame, stars, s) for frame, s in zip(z, seeing, strict=True)]
        )
    template = np.median(z[:-2], axis=0)
    bad = ~good[:-2].all(0)
    if not new:
        bad |= abs(template) > 7
    else:
        bad |= abs(template) > 35
    bad = maximum_filter(bad, 9)
    out = []
    for j, frame in enumerate(z):
        mask = bad | maximum_filter(~good[j], 9)
        v = gaussian_filter(np.clip(frame - template, -15, 15), 1.2)
        sd = 1.4826 * np.median(abs(v[~mask])) if not mask.all() else 0
        if not sd > 0:
            out.append(np.full_like(v, -100.0))
            continue
        out.append(np.where(mask, -100.0, v / sd))
    return np.asarray(out, dtype="f")


def search(train, t):
    import stack

    span = np.ptp(t)
    step = max(0.25, min(1.0, 1.5 / span))
    grid = np.arange(-int(8 / step), int(8 / step) + 1) * step
    v = np.array([(x, y) for x in grid for y in grid if 1 <= np.hypot(x, y) <= 8])
    shifts = np.rint(t[None, :, None] * v[:, None, :]).astype("i")
    offsets = np.ascontiguousarray(shifts[:, :, 0] + WIDTH * shifts[:, :, 1], dtype="i")
    score, idx = stack.search(train, offsets, int(np.ceil(8 * max(abs(t)))) + 6)
    y, x = np.unravel_index(score.argmax(), score.shape)
    if score[y, x] < 8:
        return None
    return np.array([x, y]), v[idx[y, x]]


def forecast(cube, t, stars, seeing, new):
    # No held-out image contributes to a velocity, mask, scale or reference.
    image = filtered(cube, stars, seeing, new)
    if image is None:
        return None
    fit = search(image[:-2], t[:-2])
    if fit is None:
        return None
    x, v = fit
    future = x + t[-2:, None] * v
    if np.min(future) < 2 or np.max(future) >= WIDTH - 2:
        return None
    tests = [
        float(a[j, i])
        for a, (i, j) in zip(image[-2:], np.rint(future).astype(int), strict=True)
    ]
    return dict(x=x.tolist(), v=v.tolist(), future=future.tolist(), tests=tests)


def predict(seed, i, job):
    cube, t, stars, seeing = data(job)
    # Select by catalogue and geometry alone. No fitted residuals or truth used.
    dist = np.linalg.norm(stars[:, :2] - WIDTH // 2, axis=1)
    anchor = stars[np.argmin(dist + 20 * np.maximum(stars[:, 2] - 17, 0)), :2]
    v, offset, flux, which = design(seed, i)
    x = anchor + offset
    y = cube.copy()
    for frame, (a, b), s in zip(y, x + t[:, None] * v, seeing, strict=True):
        frame += (
            flux
            * np.exp(-0.5 * ((X - a) ** 2 + (Y - b) ** 2) / s**2)
            / (2 * np.pi * s * s)
        )
    pairs = [cube, cube]
    pairs[which] = y
    return dict(
        id=fields.c.base.key(seed, i, "sky-id").hex()[:24],
        anchor=anchor.tolist(),
        hours=t.tolist(),
        outputs=[
            [forecast(frame, t, stars, seeing, new) for new in [False, True]]
            for frame in pairs
        ],
    )
