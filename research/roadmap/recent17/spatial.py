"""Fixed two-position TESS extraction. Construct the model without measuring flux."""

import csv
import io
import json
import sys
import zipfile
import zlib
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import windows
from repeat import read, require, seal, sha

audit = windows.audit
NAMES = ("primary", "secondary")
Y, X = np.indices((9, 9))
PLANE = np.stack([np.ones_like(X), X - 4, Y - 4], axis=-1).reshape(-1, 3)


def positions(work):
    require(sha(work / "frame.json") == read(HERE / "lock.json")["frame"], "frame")
    row = min(read(work / "frame.json"), key=lambda x: x["sha256"])
    faint = work / "fits" / (row["ident"] + ".fits")
    require(sha(faint) == row["sha256"], "faint")
    require(
        sha(work / "products.json") == read(HERE / "aperture-lock.json")["files"],
        "products",
    )
    raw = read(work / "products.json")
    url = min(k for k in raw if k.endswith("llc.fits"))
    bright = work / "standard" / url.split("/")[-1]
    require(sha(bright) == raw[url]["digest"], "bright")
    a, b = map(fits.getheader, (faint, bright))
    require(int(a["TPFORG"]) == b["KEPLERID"] != row["kic"], "pixel owner")
    field = list(csv.DictReader((work / "data/f.csv").read_text().splitlines()))
    rows = [
        s
        for s in (work / "data/t.tsv").read_text().splitlines()
        if s.strip() and not s.startswith("#")
    ]
    tic = list(csv.DictReader([rows[0], *rows[3:]], delimiter="\t"))
    stars = []
    extra = []
    for head in (a, b):
        pos = SkyCoord(head["RA_OBJ"], head["DEC_OBJ"], unit="deg")
        (g,) = [s for s in field if audit.sep(s, pos) < 1]
        (t,) = [
            s
            for s in tic
            if audit.sep({"ra": s["RAJ2000"], "dec": s["DEJ2000"]}, pos) < 1
        ]
        require(g["source_id"] == t["GAIA"].strip(), "ID disagreement")
        if head is a:
            require(g["source_id"] == a["GAIAID"].split()[-1], "KBONUS match")
        flux = 10 ** ((20.44 - float(t["Tmag"])) / 2.5)
        stars.append((g, flux))
        extra.append(sum(audit.sep(s, pos) < 4 for s in field) - 1)
    require(stars[0][0]["source_id"] != stars[1][0]["source_id"], "duplicate")
    return stars, {
        "gaia": len(field),
        "tic": len(tic),
        "other_within_4_arcsec": extra,
        "flux_ratio": round(stars[1][1] / stars[0][1], 1),
    }


def xy(star, t, wcs):
    dt = 2000 + (np.median(t) + audit.BKJD - 2451545) / 365.25 - 2016
    coord = SkyCoord(float(star["ra"]), float(star["dec"]), unit="deg")
    offset = coord.spherical_offsets_by(
        *(float(star[k]) * dt * audit.u.mas for k in ("pmra", "pmdec"))
    )
    return np.array(wcs.world_to_pixel(offset), dtype=float)


def model(data, h):
    cam, ccd = (h[0].header[k] for k in ("CAMERA", "CCD"))
    head = h[1].header
    require(
        all(head[f"{i}CRP5P"] == head[f"{i}CDL5P"] == 1 for i in [1, 2]),
        "physical frame",
    )
    # Both physical FITS coordinates already include the 44 collateral columns.
    col, row = [head[f"{i}CRV5P"] for i in [1, 2]]

    def bracket(values, point):
        j = np.searchsorted(values, point)
        require(0 < j < len(values), "outside model")
        return values[j - 1 : j + 1]

    xs = bracket([45, 557, 1069, 1580, 2092], col + 4)
    ys = bracket([1, 513, 1025, 1536, 2048], row + 4)
    images = {}
    for y in ys:
        for x in xs:
            (path,) = data.glob(f"tess*-prf-{cam}-{ccd}-row{y:04d}-col{x:04d}.fits")
            a, meta = fits.getdata(path, header=True)
            require(
                a.shape == (117, 117)
                and meta["VERSION"] == "UPDATED_2.0"
                and (
                    meta["CAM"],
                    meta["CCD"],
                    meta["CCD_CREF"],
                    meta["CCD_RREF"],
                    meta["NSAMP"],
                )
                == (cam, ccd, x, y, 9)
                and meta["CRPIX1P"] == meta["CRPIX2P"] == 59
                and np.allclose([meta["CDELT1P"], meta["CDELT2P"]], 1 / 9),
                "PRF header",
            )
            require(
                np.allclose(a.reshape(13, 9, 13, 9).sum(axis=(0, 2)), 1, atol=1e-6),
                "normalization",
            )
            images[x, y] = a

    def profile(point):
        x, y = point
        u = (col + x - xs[0]) / (xs[1] - xs[0])
        v = (row + y - ys[0]) / (ys[1] - ys[0])
        require(0 <= u <= 1 and 0 <= v <= 1, "extrapolation")
        image = sum(
            wx * wy * images[i, j]
            for i, wx in zip(xs, [1 - u, u])
            for j, wy in zip(ys, [1 - v, v])
        )
        index = np.array([58 + 9 * (Y - y), 58 + 9 * (X - x)])
        require(index.min() >= 0 and index.max() <= 116, "footprint")
        return map_coordinates(image, index, order=1).ravel()

    return profile


def operator(profile, points):
    prf = np.column_stack([profile(p) for p in points])
    shifts = [
        np.column_stack([profile(p + delta) for p in points])
        for delta in [(0.1, 0), (-0.1, 0), (0, 0.1), (0, -0.1)]
    ]
    columns = np.column_stack(
        [prf, PLANE, (shifts[0] - shifts[1])[:, 1], (shifts[2] - shifts[3])[:, 1]]
    )
    weights = np.linalg.pinv(columns)[:2]
    require(np.allclose(weights @ columns, np.eye(2, 7), atol=1e-9), "not separable")
    scale = [
        np.linalg.norm(weights[j])
        / np.linalg.norm(np.linalg.pinv(np.column_stack([prf[:, j], PLANE]))[0])
        for j in range(2)
    ]
    leak = np.array([weights @ s for s in shifts])
    stats = {
        "pixels": round(float(np.linalg.norm(points[1] - points[0])), 3),
        "noise_factor": [round(float(x), 3) for x in scale],
        "leak_max": [round(float(max(abs(leak[:, 1 - j, j]))), 4) for j in range(2)],
    }
    return weights, prf, stats


def forecasts(spec, t):
    centers = []
    hold = []
    for index, width in enumerate(spec["widths"]):
        phase = spec["phase"] if index else 0
        h, p = spec["predictions"][0]
        cycle = round((np.median(t) - h) / p - phase) + phase
        for k in (cycle - 1, cycle, cycle + 1):
            pivot = h + k * p
            c = spec["variance"]
            err = np.sqrt(c["epoch_var"] + 2 * k * c["cross"] + k * k * c["period_var"])
            grid = [
                e + (round((pivot - e) / q - phase) + phase) * q
                for e, q in spec["predictions"]
            ]
            grid.extend([pivot - 2 * err, pivot + 2 * err])
            if k == cycle:
                centers.append(grid[:2])
            hold.extend((s - 1.6 * width, s + 1.6 * width) for s in grid)
    return centers, np.array(hold)


def visits(work):
    lock = read(HERE / "windows-lock.json")
    require(
        lock["sources"] == windows.sources()
        and lock["forecast"] == sha(work / "ephemeris.json")
        and lock["inputs"] == sha(work / "visit-metadata.json"),
        "timings",
    )
    spec = read(work / "ephemeris.json")
    stars, _ = positions(work)
    known = read(HERE / "windows.json")
    for label, item in sorted(read(work / "visit-metadata.json")["inputs"].items()):
        sector = str(int(label[3:]))
        keys = [i for i, name in enumerate(NAMES) if known[sector][name]]
        if not keys:
            continue
        (i,) = keys
        blob = zlib.decompress(
            (
                Path.home() / ".local/share/forbit/packed-tess" / item["sha256"]
            ).read_bytes()
        )
        require(
            audit.digest(blob) == item["sha256"] and len(blob) == item["bytes"],
            "TESS hash",
        )
        with zipfile.ZipFile(io.BytesIO(blob)) as z:
            (name,) = [x for x in z.namelist() if x.endswith(".fits")]
            with fits.open(io.BytesIO(z.read(name)), memmap=False) as h:
                require(
                    h[0].header["SECTOR"] == int(sector)
                    and h[1].columns["FLUX"].unit == "e-/s",
                    "product",
                )
                head = h[1].header
                data = h[1].data
                good = (data["QUALITY"] == 0) & np.isfinite(data["TIME"])
                t = data["TIME"][good] + head["BJDREFI"] + head["BJDREFF"] - audit.BKJD
                dt = head["TIMEDEL"]
                require(
                    windows.opportunity(t, dt, spec, i) == known[sector][NAMES[i]],
                    "sampling",
                )
                wcs = WCS(h[2].header)
                pts = [xy(star, t, wcs) for star, _ in stars]
                weights, prf, stats = operator(model(work / "data", h), pts)
                centers, hold = forecasts(spec, t)
                yield (
                    sector,
                    i,
                    t,
                    dt,
                    spec["widths"][i],
                    centers[i],
                    hold,
                    weights,
                    prf,
                    stats,
                    data,
                    good,
                )


def design(work):
    stars, field = positions(work)
    files = sorted(
        [
            work / "data/f.csv",
            work / "data/t.tsv",
            *(work / "data").glob("tess*-prf-*.fits"),
        ]
    )
    sources = [
        "spatial.py",
        "Separation.md",
        "windows-lock.json",
        "windows.json",
        "apertures.json",
        "repeat.py",
        "calibrate.py",
    ]
    result = {
        "files": seal([sha(p) for p in files]),
        "models": len(files) - 2,
        "sources": {name: sha(HERE / name) for name in sources},
        "field": field,
        "visits": {},
    }
    phases = read(HERE / "apertures.json")["phases"]
    for sector, i, t, _, _, centers, hold, weights, prf, stats, _, _ in visits(work):
        loss = phases[("main", "fitted")[i]][1]["psf_ppm"] * 1e-6
        result["visits"][sector] = {
            **stats,
            "kind": NAMES[i],
            "loss_eps": [round(float(f * loss), 5) for _, f in stars],
            "prediction": seal(
                [
                    centers,
                    hold.tolist(),
                    t.tolist(),
                    np.round(weights, 8).tolist(),
                    np.round(prf, 8).tolist(),
                ]
            ),
        }
    return result


if __name__ == "__main__":
    print(
        json.dumps(design(Path(sys.argv[1])), allow_nan=False, sort_keys=True, indent=2)
    )
