"""Replay a pinned companion or infrared packet. No network or queue transitions."""

import argparse
import csv
import io
import math
import sqlite3

import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from scipy.optimize import least_squares, brentq

import companion_review
import lab_review
from common import DATA, DB, HERE, RAW, archive_sources, fb, sha, utc, write_json


def pinned(ref):
    from cutouts import ensure

    ensure(RAW, ref)
    path = RAW / ref["sha256"]
    if sha(path) != ref["sha256"]:
        raise ValueError("Changed archive input")
    return path


def velocity(c, key, doc):
    import pyarrow.ipc as ipc

    evidence = doc["evidence"]
    unit = lab_review.task_for(c, key)
    (ref,) = [
        v
        for v in doc["inputs"]
        if "RvsEpochParametersSingle" in v["url"]
        and v["url"].endswith("#projection-v1=" + doc["target"])
    ]
    rows = ipc.open_file(pinned(ref)).read_all().to_pylist()
    best = evidence["solution"]["models"][0]
    bias = float(evidence["row"]["tentative_parallax_bias"])
    if (
        companion_review.velocity_check(rows, unit, best, bias)
        != evidence["deep"]["velocity"]
    ):
        raise ValueError("Velocity replay discrepancy")
    dates, y, err = np.asarray(
        [
            (r["obs_time_rv"], r["radial_velocity"], r["radial_velocity_error"])
            for r in rows
            if r["rv_validity_flag"] and r["rv_assumed_sb2"] is False
        ],
        float,
    ).T
    x = companion_review.orbital_velocity(unit, best, bias, dates - 2739.375)
    if len(x) < 12 or min(err) <= 0 or not np.isfinite(x + y + err + dates).all():
        raise ValueError("Insufficient valid RVs")
    # No free period, phase or amplitude. Determine the node and systemic
    # velocity from the other time blocks independently for every prediction.
    block = np.floor((dates - min(dates)) / 365.25).astype(int)
    if len(set(block)) < 3:
        raise ValueError("Too few seasons")
    folds = []
    for index in sorted(set(block)):
        train = block != index
        w = err[train] ** -2

        def fit(curve, train=train, w=w):
            delta = y - curve
            z = (delta - np.average(delta[train], weights=w)) / err
            return float(z[train] @ z[train]), float(z[~train] @ z[~train])

        pos, neg = fit(x), fit(-x)
        pred, node = min((pos, 1), (neg, -1), key=lambda pair: pair[0][0])
        line = np.polyfit(dates[train] - dates.min(), y[train], 1, w=1 / err[train])
        residual = (y - np.polyval(line, dates - dates.min())) / err
        folds.append(
            dict(
                block=int(index),
                n=int((~train).sum()),
                node=node,
                orbit=round(pred[1], 3),
                constant=round(fit(0)[1], 3),
                trend=round(float(residual[~train] @ residual[~train]), 3),
            )
        )
    # Separate RV-only mass function. Edge-on gives the lowest secondary
    # mass for a given primary, assuming a two-body single-lined orbit.
    field = evidence["field_check"]["field"]
    (sb,) = [v for v in field["solutions"] if v["solution_type"] == "SB1"]
    f = (
        (float(sb["semi_amplitude_primary"]) * 1000) ** 3
        * float(sb["period"])
        * 86400
        * (1 - float(sb["eccentricity"]) ** 2) ** 1.5
        / (2 * math.pi * 1.3271244e20)
    )
    masses = sorted(set([1.0, 1.5, 2.0, float(evidence["row"]["m1"]), 3.0]))
    floors = [
        dict(
            primary=m,
            minimum=round(brentq(lambda z, m=m: z**3 / (m + z) ** 2 - f, 0, 100), 4),
        )
        for m in masses
    ]
    return dict(
        kind="velocity",
        folds=folds,
        visits=len(y),
        days=best["days"],
        flag=field["mass"]["flag"],
        function_solar=round(f, 5),
        floors=floors,
        score={
            k: round(sum(r[k] for r in folds), 2)
            for k in ("orbit", "constant", "trend")
        },
        limit="Gaia-only time blocks reuse the same source. The SB1 minimum assumes fixed elements and primary mass. Neither test identifies the companion.",
    )


def offset_test(stamp, w1):
    # Recover the pixel offset between W1 and W3 using the two recorded
    # sub-pixel catalogue origins, not the center of the thumbnails.
    p = np.array(stamp["pixels"], float)
    yy, xx = np.indices(p.shape)
    xx = xx - stamp["x"] - (w1["centroid_x"] - w1["x"])
    yy = yy - stamp["y"] - (w1["centroid_y"] - w1["y"])
    use = np.hypot(xx, yy) <= 5
    x, y, flux = xx[use], yy[use], p[use]
    scale = max(np.ptp(flux), 1.0e-12)
    flux = (flux - np.median(flux)) / scale
    results = []
    # Sampling sensitivity only. Neighboring resampled pixels are correlated.
    for width in (6.0, 6.5, 7.0, 8.0):
        sigma = width / 2.355 / 2.75

        def residual(v, sigma=sigma):
            a, b, c, d = v[:4]
            dx, dy = v[4:] if len(v) > 4 else (0.0, 0.0)
            return (
                a * np.exp(-0.5 * ((x - dx) ** 2 + (y - dy) ** 2) / sigma**2)
                + b
                + c * x
                + d * y
                - flux
            )

        def fit(mask, free, residual=residual):
            start = [1.0, 0.0, 0.0, 0.0] + ([0.0, 0.0] if free else [])
            fit = least_squares(
                lambda v: residual(v)[mask],
                start,
                bounds=(
                    [0.0, -2.0, -1.0, -1.0] + ([-2.0, -2.0] if free else []),
                    [4.0, 2.0, 1.0, 1.0] + ([2.0, 2.0] if free else []),
                ),
            )
            if not fit.success or fit.x[0] <= 0:
                raise ValueError("W3 image model failed")
            return fit.x, residual(fit.x)[~mask]

        total = np.zeros(2)
        for parity in (0, 1):
            mask = (np.sum(np.indices(p.shape), axis=0)[use] % 2) == parity
            for i in (0, 1):
                _, z = fit(mask, i)
                total[i] += z @ z
        coeff, _ = fit(np.ones(len(x), bool), True)
        results.append(
            dict(
                fwhm=width,
                offset=round(float(np.linalg.norm(coeff[4:]) * 2.75), 3),
                loss_ratio=round(float(total[1] / total[0]), 4),
            )
        )
    return results


def infrared(doc):
    from infrared import extract

    evidence = doc["evidence"]
    image = evidence["imaging"]
    if (
        fb.identity({k: v for k, v in image.items() if k != "digest"})
        != image["digest"]
    ):
        raise ValueError("Image provenance mismatch")
    bands = image["result"]["bands"]
    w1, w3 = bands["W1"], bands["W3"]
    (cutout,) = [r for r in image["raw"] if "unwise.me/cutout_fits" in r["url"]]
    replay = extract(pinned(cutout).read_bytes(), image["inputs"])[0]
    for band in ("W1", "W3"):
        if not np.allclose(
            replay[band]["stamp"]["pixels"],
            bands[band]["stamp"]["pixels"],
            rtol=0,
            atol=0,
        ):
            raise ValueError("Image pixels differ from pinned cutout")
    if w1["file"].split("-w1-")[0] != w3["file"].split("-w3-")[0]:
        raise ValueError("Mixed image tiles")

    def position(b):
        return SkyCoord(**b["centroid"], unit="deg")

    (ref,) = [
        v
        for v in doc["inputs"]
        if "gea.esac.esa.int" in v["url"] and "gaia_source" in v["url"]
    ]
    stars = list(
        csv.DictReader(io.StringIO(pinned(ref).read_text(encoding="utf-8-sig")))
    )
    if len(stars) >= 100:
        raise ValueError("Truncated Gaia field")
    distances = []
    for star in stars:
        pos = SkyCoord(float(star["ra"]), float(star["dec"]), unit="deg")
        moving = bool(star["pmra"] and star["pmdec"])
        if moving:
            dt = 2010.5 - float(star["ref_epoch"])
            pos = pos.spherical_offsets_by(
                float(star["pmra"]) * dt * u.mas, float(star["pmdec"]) * dt * u.mas
            )
        distances.append(
            dict(
                id=star["source_id"],
                propagated=moving,
                w1=round(float(pos.separation(position(w1)).arcsec), 3),
                w3=round(float(pos.separation(position(w3)).arcsec), 3),
            )
        )
    distances.sort(key=lambda v: v["w3"])
    (counterpart,) = [
        v for v in distances if v["id"] == evidence["counterpart"]["source_id"]
    ]
    tests = offset_test(replay["W3"]["stamp"], replay["W1"]["stamp"])
    return dict(
        kind="infrared",
        counterpart=counterpart,
        neighbors=distances[:3],
        models=tests,
        relative=round(float(position(w1).separation(position(w3)).arcsec), 3),
        ratio=round(w3["profile"]["flux_mjy"] / w3["flux_mjy"], 3),
        limit="Approximate 2010.5 positions and Gaussian profiles. Pixel splits reuse the same WISE images and cannot establish the source of the excess.",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("targets", nargs="+")
    args = parser.parse_args()
    c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=10)
    folder = DATA / "rechecks"
    folder.mkdir(exist_ok=True)
    version = archive_sources(
        [
            HERE / f
            for f in (
                "recheck.py",
                "infrared.py",
                "companion_review.py",
                "orbit_worker.py",
                "lab_review.py",
            )
        ]
    )
    output = {}
    for target in args.targets:
        ((key,),) = c.execute(
            "select digest from lab_result where target=? and lane in ('Companions','Infrared')",
            (target,),
        )
        doc = lab_review.packet(c, key)
        if doc["target"] != target:
            raise ValueError("Target mismatch")
        result = (
            velocity(c, key, doc) if doc["program"] == "Companions" else infrared(doc)
        )
        report = dict(
            target=target,
            parent=key,
            files=version,
            deps=fb.versions(),
            result=result,
            blockers=doc["evidence"]["blockers"],
            promoted=False,
        )
        digest = fb.identity(report)
        write_json(folder / (digest + ".json"), report)
        output[target] = dict(digest=digest, **report)
        print(target, digest, flush=True)
    write_json(folder / "latest.json", dict(stamp=utc(), reports=output))


if __name__ == "__main__":
    main()
