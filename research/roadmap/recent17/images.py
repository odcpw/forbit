"""Retrospective ZTF stamps. Estimate shared seeing before fitting the three stars."""

import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import shifts
from sparse import audit, coordinates, positions, read, require, seal, sha


def sky(work):
    field = audit.table(work / "data/f.csv")
    points = audit.SkyCoord(
        [float(r["ra"]) for r in field], [float(r["dec"]) for r in field], unit="deg"
    )
    target = coordinates(positions(work)[0][0][0], 2016)
    radius = points.separation(target).arcsec
    close = [field[i] for i in np.argsort(radius) if radius[i] < 4]
    require(len(close) == 3, "field changed")
    refs = [
        r
        for r, d, point in zip(field, radius, points, strict=True)
        if 10 < d <= 50
        and r["pmra"]
        and r["pmdec"]
        and 13 < float(r["phot_g_mean_mag"] or "nan") < 18.5
        and sum(points.separation(point).arcsec < 8) == 1
    ]
    return close, refs


def roster(work):
    _, t, rows, groups, off, trials = shifts.inputs(work)
    mask, n = trials["primary_refit"][0]
    groups = np.array(groups)
    cycles = sorted(set(n[mask]))
    plans = []
    for i in sorted(np.flatnonzero(mask), key=lambda j: t[j]):
        indices = [int(i)]
        for sign in (-1, 1):
            use = np.flatnonzero(off & (groups == groups[i]) & ((t - t[i]) * sign > 0))
            indices += list(map(int, use[np.argsort(abs(t[use] - t[i]))[:2]]))
        require(len(indices) == 5, "insufficient support")
        plans.append((cycles.index(n[i]) + 1, indices))
    require(
        len(plans) == 11 and len({j for _, v in plans for j in v}) == 55,
        "duplicate images",
    )
    return rows, plans


def stamp(work, j, row, stars):
    file = work / "field" / f"img-{j:04d}.fits"
    if not file.is_file():
        return None
    require(
        sha(file) == read(file.with_suffix(".fits.meta"))["sha256"], "image changed"
    )
    h = fits.getheader(file)
    require(
        h["EXPID"] == int(row["expid"])
        and h["FIELDID"] == int(row["field"])
        and h["FILTER"] == "ZTF_" + row["filtercode"][1:]
        and h["CCDID"] == int(row["ccdid"], 0)
        and h["QID"] == int(row["qid"], 0)
        and h["IMGTYPE"] == "object"
        and abs(h["OBSMJD"] - float(row["mjd"])) < 1e-6,
        "image identity",
    )
    wcs = WCS(h)
    epoch = audit.Time(h["OBSMJD"], format="mjd", scale="utc").jyear
    points = []
    for g in stars:
        pos = (
            coordinates(g, epoch)
            if g["pmra"] and g["pmdec"]
            else audit.SkyCoord(float(g["ra"]), float(g["dec"]), unit="deg")
        )
        points.append(wcs.world_to_pixel(pos))
    xy = np.array(points, dtype=float)
    require(
        np.max(abs(xy[0] - np.array([h["NAXIS1"], h["NAXIS2"]]) / 2)) < 2
        and np.max(abs(xy[:3] - xy[0])) < 5,
        "pointing",
    )
    return file, xy, float(h["SEEING"]), float(h["SATURATE"])


def design(work):
    rows, plans = roster(work)
    close, refs = sky(work)
    inputs = []
    widths = []
    for _, indices in plans:
        for j in indices:
            rec = stamp(work, j, rows[j], close + refs)
            if rec:
                file, _, width, _ = rec
                widths.append(width)
                inputs.append(sha(file))
            else:
                inputs.append(None)
    return {
        "sources": {
            k: sha(HERE / k)
            for k in (
                "images.py",
                "Images.md",
                "Field.md",
                "shifts.py",
                "sparse-lock.json",
                "shifts-lock.json",
            )
        },
        "roster": seal([plans, [r["source_id"] for r in close + refs], inputs]),
        "images": len(widths),
        "planned": len(inputs),
        "reference_stars": len(refs),
        "seeing_pixels": np.round(np.quantile(widths, [0, 0.5, 1]), 3).tolist()
        if widths
        else None,
    }


SUB = np.mgrid[-1:2, -1:2].reshape(2, -1).T / 3


def profile(coords, points, shape):
    # Moffat FWHM to scale radius, with a normalized integrated template.
    alpha2 = shape[2] ** 2 / (4 * (2 ** (1 / 3.5) - 1))
    dx = coords[:, None, None, :] + SUB - points[:, None, :] - shape[:2]
    return (
        2.5
        / (np.pi * alpha2)
        * np.mean((1 + np.sum(dx * dx, axis=-1) / alpha2) ** -3.5, axis=-1)
    )


def patch(image, point, radius, saturation):
    x, y = np.rint(point).astype(int)
    offsets = np.mgrid[-radius : radius + 1, -radius : radius + 1].reshape(2, -1).T
    coords = offsets + [x, y]
    if np.any(coords < 0) or np.any(coords >= image.shape[::-1]):
        return None
    v = image[coords[:, 1], coords[:, 0]].astype(float)
    if not np.isfinite(v).all() or np.any(v >= saturation):
        return None
    return v, coords, np.column_stack((np.ones(len(v)), offsets))


def reference(image, point, width, saturation):
    piece = patch(image, point, 5, saturation)
    if not piece:
        return None
    v, coords, plane = piece

    def solve(shape):
        design = np.column_stack((profile(coords, point[None, :], shape), plane))
        coeff = np.linalg.lstsq(design, v, rcond=None)[0]
        return v - design @ coeff, coeff[0]

    fit = least_squares(
        lambda p: solve(p)[0],
        [0, 0, np.clip(width, 1, 6)],
        bounds=([-1, -1, 1], [1, 1, 6]),
    )
    amplitude = solve(fit.x)[1]
    if fit.success and not fit.active_mask.any() and amplitude > 0:
        return fit.x, float(amplitude)
    return None


def extract(rec):
    if not rec:
        return None, 0
    file, xy, width, saturation = rec
    image = fits.getdata(file)
    refs = {
        i: fit
        for i, p in enumerate(xy[3:])
        if (fit := reference(image, p, width, saturation))
    }
    piece = patch(image, xy[0], 7, saturation)
    if not piece or len(refs) < 3:
        return None, len(refs)
    v, coords, plane = piece
    shape = np.median([q[0] for q in refs.values()], axis=0)
    templates = profile(coords, xy[:3], shape)
    design = np.column_stack((templates, plane))
    if np.linalg.matrix_rank(design) < 6:
        return None, len(refs)
    weight = np.linalg.pinv(design)[:3]
    require(np.allclose(weight @ design, np.eye(3, 6), atol=1e-8), "image projection")
    transfer = [weight @ profile(coords, xy[:3], q[0]) for q in refs.values()]
    return (weight @ v, refs, transfer, np.linalg.cond(templates), shape), len(refs)


def loss(frames, common, j, baseline):
    amp = np.array([[item[1][k][1] for k in common] for item in frames])
    scale = np.median(amp / np.median(amp[baseline], axis=0), axis=1)
    signal = np.array([item[0] for item in frames]) / scale[:, None]
    ref = np.median(signal[baseline], axis=0)
    if sum(ref) <= 0:
        return None
    return (ref - signal[j]) / sum(ref)


def compare(frames):
    if any(q is None for q in frames):
        return {"missing": "stamp"}
    common = sorted(set.intersection(*(set(f[1]) for f in frames)))
    if len(common) < 3:
        return {"missing": "calibration"}
    indices = [1, 2, 3, 4]
    observed = loss(frames, common, 0, indices)
    if observed is None:
        return {"missing": "baseline"}
    null = []
    votes = np.zeros((3, 3), dtype=int)
    for j in indices:
        control = loss(frames, common, j, [k for k in indices if k != j])
        if control is None:
            continue
        null.append(control)
        for transfer in frames[j][2]:
            for k in range(3):
                fitted = control + 0.1 * transfer[:, k]
                votes[k, np.argmax(fitted)] += 1
    return {
        "common": len(common),
        "loss_ppm": np.rint(observed * 1e6).astype(int).tolist(),
        "nulls": len(null),
        "as_deep": sum(int(x[0] >= observed[0]) for x in null),
        "null_ppm": [np.rint(x * 1e6).astype(int).tolist() for x in null],
        "injection_votes": votes.tolist(),
    }


def measure(work):
    require(design(work) == read(HERE / "images-lock.json"), "design")
    rows, plans = roster(work)
    close, refs = sky(work)
    results = []
    for cycle, idx in plans:
        frames = []
        counts = []
        for j in idx:
            frame, n = extract(stamp(work, j, rows[j], close + refs))
            frames.append(frame)
            counts.append(n)
        stats = compare(frames)
        results.append(
            {
                "cycle": cycle,
                "filter": rows[idx[0]]["filtercode"],
                "valid_refs": counts,
                "profile_condition": [
                    round(float(q[3]), 3) if q else None for q in frames
                ],
                "width_pixels": [
                    round(float(q[4][2]), 3) if q else None for q in frames
                ],
                **stats,
            }
        )
    return results


def report(rows):
    require(len(rows) == 11, "events")
    valid = [r for r in rows if "loss_ppm" in r]
    medians = {}
    for c in sorted({r["cycle"] for r in valid}):
        medians[str(c)] = np.median(
            [r["loss_ppm"] for r in valid if r["cycle"] == c], axis=0
        ).tolist()
    return {
        "usable": len(valid),
        "cycles_ppm": medians,
        "median_ppm": np.median(list(medians.values()), axis=0).tolist()
        if medians
        else None,
        "injection_votes": np.sum(
            [r["injection_votes"] for r in valid], axis=0
        ).tolist(),
        "null_comparisons": sum(r["nulls"] for r in valid),
        "null_as_deep": sum(r["as_deep"] for r in valid),
    }


if __name__ == "__main__":
    if len(sys.argv) == 1:
        require(
            sha(HERE / "images.json") == read(HERE / "field-seal.json")["images"],
            "measurements",
        )
        value = report(read(HERE / "images.json"))
    else:
        value = {"freeze": design, "measure": measure}[sys.argv[1]](Path(sys.argv[2]))
    print(json.dumps(value, sort_keys=True, indent=2, allow_nan=False))
