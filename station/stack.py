"""Slow moving objects in registered archival ZTF cutouts. Unconfirmed analysis only."""

import json, sys, math, fcntl, traceback, time, gzip, shutil
import numpy as np
from scipy.ndimage import map_coordinates, gaussian_filter, maximum_filter
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from common import (
    DATA,
    HERE,
    ROOT,
    connect,
    fb,
    utc,
    sha,
    get,
    cached_extra,
    write_json,
    push,
    fieldkey,
)
import motion, follow
from archive import pointer
from datetime import date, timedelta

WIDTH = 768


def read_frames(paths, p):
    y, x = np.indices((WIDTH, WIDTH))
    ra = p["ra"] + (x - WIDTH // 2) / (3600 * np.cos(np.deg2rad(p["dec"])))
    dec = p["dec"] + (y - WIDTH // 2) / 3600
    images = []
    meta = []
    for key in sorted(k for k in paths if k.startswith("image")):
        with fits.open(paths[key]) as h:
            hdr = h[0].header
            jd = motion.midtime(hdr)
            if (
                Time(jd, format="jd").isot[:10] != p["date"]
                or "ZTF" not in hdr["OBSERVER"]
            ):
                raise ValueError("wrong observation")
            i, j = WCS(hdr).world_to_pixel_values(ra, dec)
            z = map_coordinates(h[0].data.astype("f"), (j, i), order=1, cval=np.nan)
            valid = np.isfinite(z)
            z -= np.nanmedian(z)
            scale = 1.4826 * np.nanmedian(abs(z))
            if not scale > 0:
                raise ValueError("blank exposure")
            images.append(np.where(valid, z / scale, np.nan))
            meta.append(
                dict(
                    jd=jd,
                    filter=hdr["FILTER"],
                    limit=hdr.get("MAGLIM"),
                    seeing=hdr.get("SEEING"),
                )
            )
    return np.array(images), meta


class UnusableSky(ValueError):
    """A deterministic lack of common pixels or measurable sky noise."""


def filter_scene(cube):
    valid = np.isfinite(cube).all(axis=0)
    im = np.nan_to_num(cube)
    static = np.median(im, axis=0)
    masked = maximum_filter((abs(static) > 7) | ~valid, size=9)
    if masked.all():
        raise UnusableSky("No unmasked common sky")
    sub = []
    for a in im:
        z = gaussian_filter(np.clip(a - static, -15, 15), 1.2)
        sd = 1.4826 * np.median(abs(z[~masked]))
        if not sd > 0:
            raise UnusableSky("No measurable sky noise")
        sub.append(np.where(masked, -100.0, z / sd))
    return np.asarray(sub, dtype="f"), masked


def search(cube, offsets, margin):
    import cupy as cp

    with (DATA / "cuda.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        kernel = cp.RawKernel((HERE / "stack.cu").read_text(), "search")
        n = len(cube)
        size = WIDTH * WIDTH
        scores = cp.empty((WIDTH, WIDTH), "f")
        ids = cp.empty_like(scores, dtype="i")
        kernel(
            ((size + 255) // 256,),
            (256,),
            (
                cp.asarray(cube),
                cp.asarray(offsets),
                np.int32(n),
                np.int32(WIDTH),
                np.int32(margin),
                np.int32(len(offsets)),
                scores,
                ids,
            ),
        )
        return scores.get(), ids.get()


def support(im, shifts, x, y):
    # Three spatially distinct detections. The score must survive removing
    # the strongest exposure. This also rejects near-simultaneous pairs.
    pts = []
    for q, (dx, dy) in enumerate(shifts):
        if im[q, y + dy, x + dx] < 3:
            continue
        if all(math.hypot(dx - u, dy - v) >= 2.5 for u, v in pts):
            pts.append((dx, dy))
    return len(pts) >= 3


def analyze(doc):
    p = doc["params"]
    files = fb.files(doc["inputs"])
    cube, meta = read_frames(files, p)
    times = np.array([r["jd"] for r in meta])
    mid = (len(times) - 1) // 2
    jd = times[mid]
    hours = (times - jd) * 24
    catalog = []
    if "jpl" in files:
        if (
            abs(float(json.loads(files["jpl"].read_text())["summary"]["obs-time"]) - jd)
            > 1e-6
        ):
            raise ValueError("wrong JPL epoch")
        catalog = motion.known(files["jpl"])
    elif not doc.get("partial"):
        raise ValueError("missing JPL catalogue")
    span = float(np.ptp(hours))
    seeing = np.median([m["seeing"] or 3 for m in meta])
    minimum = max(1.0, 1.2 * seeing / span)
    margin = int(np.ceil(8 * max(abs(hours)))) + 6
    step = max(0.25, min(1.0, 1.5 / span))
    grid = np.arange(-int(8 / step), int(8 / step) + 1) * step
    rates = np.array(
        [(a, b) for a in grid for b in grid if minimum <= np.hypot(a, b) <= 8]
    )
    result = dict(
        ra=p["ra"],
        dec=p["dec"],
        date=p["date"],
        jd=jd,
        frames=meta,
        span=span,
        side_arcsec=WIDTH - 2 * margin,
        min_rate=float(minimum),
        max_rate=8,
        step=step,
        velocities=len(rates),
        tracks=[],
        control=None,
        links=[],
    )
    if not len(rates):
        return dict(result, status="Insufficient displacement")
    shifts = np.rint(rates[:, None, :] * hours[None, :, None]).astype("i")
    offsets = np.ascontiguousarray(shifts[:, :, 0] + WIDTH * shifts[:, :, 1], dtype="i")
    try:
        im, mask = filter_scene(cube)
    except UnusableSky as exc:
        # Immutable inputs. Save the exclusion, never count it as a null search.
        return dict(
            result,
            status=str(exc),
            velocities=0,
            common_pixels=int(np.isfinite(cube).all(axis=0).sum()),
        )
    result["masked"] = round(float(mask.mean()), 5)
    score, idx = search(im, offsets, margin)
    yy, xx = np.where((score >= 8) & (score == maximum_filter(score, 11)))
    candidates = sorted(zip(xx, yy), key=lambda pt: -score[pt[1], pt[0]])
    result.update(peaks=len(candidates), status="Pending checks")
    # Reject duplicate trajectories, suppress static residuals, keep per-epoch measurements.
    cos = math.cos(math.radians(p["dec"]))
    for x, y in candidates[:100]:
        i = idx[y, x]
        east, north = map(float, rates[i])
        a, b = int(x) - WIDTH // 2, int(y) - WIDTH // 2
        if any(math.hypot(a - t["x"], b - t["y"]) < 8 for t in result["tracks"]):
            continue
        hits = []
        for q, (dx, dy) in enumerate(shifts[i]):
            xx, yy = x + dx, y + dy
            sub = im[q, yy - 2 : yy + 3, xx - 2 : xx + 3]
            if sub[2, 2] < 2.5:
                continue
            weights = np.maximum(sub - 1, 0)
            if weights.sum() == 0:
                continue
            uy, ux = np.indices(sub.shape) - 2
            cx = xx - WIDTH // 2 + (ux * weights).sum() / weights.sum()
            cy = yy - WIDTH // 2 + (uy * weights).sum() / weights.sum()
            hits.append(
                dict(
                    frame=q,
                    jd=times[q],
                    ra=p["ra"] + cx / (3600 * cos),
                    dec=p["dec"] + cy / 3600,
                    site="I41",
                    snr=round(float(sub[2, 2]), 2),
                )
            )
        if len(hits) < 3 or np.ptp([r["jd"] for r in hits]) * 24 < 0.6 * span:
            continue
        if not support(im, shifts[i], x, y):
            continue
        matches = []
        for name, pred in catalog:
            dr = float(np.linalg.norm(pred[:2] - [a, b]))
            dv = float(np.linalg.norm(pred[2:] - rates[i]))
            if dr <= 8 and dv <= 3:
                matches.append(
                    dict(name=name, arcsec=round(dr, 3), rate_delta=round(dv, 3))
                )
        result["tracks"].append(
            dict(
                x=a,
                y=b,
                ra=p["ra"] + a / (3600 * cos),
                dec=p["dec"] + b / 3600,
                east=east,
                north=north,
                score=round(float(score[y, x]), 3),
                observations=hits,
                matches=matches,
            )
        )
        if len(result["tracks"]) >= 20:
            break
    result["status"] = "Review peaks" if result["tracks"] else "No vetted peaks"
    # Re-run the whole stack with an artificial moving Gaussian before sky removal.
    rng = np.random.default_rng(int(doc["inputs"]["image0"]["sha256"][:15], 16))
    j = int(rng.integers(len(rates)))
    a, b = rates[j]
    x, y = rng.integers(margin + 8, WIDTH - margin - 8, 2)
    for q, (dx, dy) in enumerate(shifts[j]):
        tx, ty = x + dx, y + dy
        v, u = np.indices((13, 13)) - 6
        cube[q, ty - 6 : ty + 7, tx - 6 : tx + 7] += 6 * np.exp(
            -((u + dx - hours[q] * a) ** 2 + (v + dy - hours[q] * b) ** 2)
            / (2 * 1.2**2)
        )
    try:
        test, _ = filter_scene(cube)
    except UnusableSky as exc:
        return dict(result, control_excluded=str(exc))
    z, which = search(test, offsets, margin)
    view = z[y - 2 : y + 3, x - 2 : x + 3]
    by, bx = np.unravel_index(view.argmax(), view.shape)
    pick = which[y + by - 2, x + bx - 2]
    result["control"] = dict(
        east=a,
        north=b,
        x=int(x),
        y=int(y),
        peak_sigma=6,
        score=round(float(view.max()), 3),
        recovered=bool(
            view.max() >= 8
            and pick >= 0
            and support(test, shifts[pick], x + bx - 2, y + by - 2)
            and np.linalg.norm(rates[pick] - rates[j]) <= max(1.5, step * 1.5)
        ),
    )
    return result


def associate(c, r, key):
    if not r["tracks"]:
        return
    sites = None
    for other, raw in c.execute(
        "select id,doc from stacks where abs(json_extract(doc,'$.jd')-?) between .5 and 5.5",
        (r["jd"],),
    ):
        b = json.loads(raw)
        dt = (b["jd"] - r["jd"]) * 24
        for i, t in enumerate(r["tracks"]):
            for j, u in enumerate(b["tracks"]):
                if np.hypot(t["east"] - u["east"], t["north"] - u["north"]) > 2:
                    continue
                dra = (
                    ((u["ra"] - t["ra"] + 180) % 360 - 180)
                    * 3600
                    * np.cos(np.radians(t["dec"]))
                )
                ddec = (u["dec"] - t["dec"]) * 3600
                if (
                    np.hypot(
                        dra - dt * (u["east"] + t["east"]) / 2,
                        ddec - dt * (u["north"] + t["north"]) / 2,
                    )
                    > 5 + abs(dt) * 0.9
                ):
                    continue
                if sites is None:
                    r["sites"] = get(follow.SITES, "text")
                    sites = json.loads(
                        gzip.decompress(
                            fb.files({"sites": r["sites"]})["sites"].read_bytes()
                        )
                    )
                fit = follow.fit(t["observations"] + u["observations"], sites)
                r["links"].append(dict(track=i, other=other, index=j, fit=fit))


def run(c, key):
    doc = fb.read(fb.resolve(key))
    result = analyze(doc)
    if result["tracks"]:
        # Cross-check at the same reference epoch as JPL before following up.
        rad = round(doc["params"]["size"] * 0.71 + 0.04, 2)
        url = f"https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-ep={result['jd']:.6f}&-ra={result['ra']}&-dec={result['dec']}&-rd={rad}&-loc=I41&-mime=text&-output=basic"
        try:
            cone = get(url, "text")
            check = follow.sky(result, fb.files({"cone": cone})["cone"].read_bytes())
            result["skybot"] = dict(cone=cone, **check)
        except (OSError, ValueError, IndexError):
            result["skybot"] = dict(unavailable=True)
    associate(c, result, key)
    result.update(
        run=key,
        code={name: sha(HERE / name) for name in ["stack.py", "stack.cu", "follow.py"]},
        versions=fb.versions(),
    )
    digest = fb.identity(result)
    write_json(DATA / (digest + ".json"), result)
    with c:
        c.execute(
            "insert or ignore into stacks values(?,?,?)",
            (key, utc(), json.dumps(dict(result, digest=digest), allow_nan=False)),
        )
        # A bounded two-night archival check for strong tracks. Never propagate a follow-up chain.
        if doc["params"]["size"] > 0.32 and len(result["tracks"]) <= 3:
            for t in [
                x
                for i, x in enumerate(result["tracks"])
                if not x["matches"]
                and "matches" in result["skybot"]
                and not result["skybot"]["matches"][i]
                and x["score"] >= 10
                and len(x["observations"]) >= 4
            ][:2]:
                for n in (-1, 1):
                    p = dict(
                        date=str(
                            date.fromisoformat(result["date"]) + timedelta(days=n)
                        ),
                        ra=round(
                            (
                                t["ra"]
                                + n * t["east"] / 150 / math.cos(math.radians(t["dec"]))
                            )
                            % 360,
                            4,
                        ),
                        dec=round(t["dec"] + n * t["north"] / 150, 4),
                        size=0.32,
                    )
                    push(c, "ztf", fieldkey(p), 52, p)
    print(
        key[:12],
        result["velocities"],
        len(result["tracks"]),
        result["control"],
        flush=True,
    )


def partial(c):
    # Work only from locally hash-verified exposures. Leave the original job open.
    scanned = 0
    rows = c.execute("""select j.key,j.args,p.frames from jobs j left join partial_stacks p on j.key=p.key
    where lane='ztf' and j.finished is null and j.attempts>0 and j.key not like 'survey %' order by j.due""").fetchall()
    for key, args, old in rows:
        p = json.loads(args)
        url = motion.query(
            dict(p, date=p.get("start", p["date"])), 60 if "start" in p else 1
        )
        metadata = cached_extra(url, "table")
        if metadata is None:
            continue
        try:
            inputs = dict(metadata=metadata)
            urls = list(motion.images(fb.files(inputs)["metadata"], p))
            available = [v for v in urls if pointer(v).exists()]
            if not max(3, (old or 0) + 1) <= len(available) < len(urls):
                continue
            for j, u in enumerate(available):
                inputs["image" + str(j)] = get(u)
            files = fb.files(inputs)
            mid = [
                motion.midtime(fits.getheader(files["image" + str(i)]))
                for i in range(len(available))
            ]
            if np.ptp(mid) * 24 < 0.5 or np.any(np.diff(mid) <= 0):
                continue
            doc = dict(
                partial=True,
                params=p,
                inputs=inputs,
                requested=len(urls),
                utc=utc(),
                code=sha(HERE / "stack.py"),
                kernel=sha(HERE / "stack.cu"),
            )
            r = analyze(doc)
            # No follow-up or catalogue disposition on incomplete series.
            doc["result"] = r
            digest = fb.identity(doc)
            write_json(DATA / (digest + ".json"), doc)
            with c:
                c.execute(
                    "insert or replace into partial_stacks values(?,?,?,?,?)",
                    (key, digest, len(available), len(urls), len(r["tracks"])),
                )
            print("Partial", key, len(available), len(urls), digest, flush=True)
            scanned += 1
            if scanned >= 5:
                break
        except Exception:
            traceback.print_exc()


def main(c):
    from archive_space import archive_has_room
    while True:
        jobs = c.execute(
            "select id from records where source='ztf' and id not in (select id from stacks) order by stamp desc limit 40"
        ).fetchall()
        if not jobs and archive_has_room(ROOT):
            partial(c)
        if not jobs or shutil.disk_usage(ROOT).free < 120 * 2**30:
            time.sleep(90)
            continue
        for row in jobs:
            try:
                run(c, row[0])
            except Exception:
                traceback.print_exc()
                time.sleep(30)
            time.sleep(3)


if __name__ == "__main__":
    c = connect()
    if len(sys.argv) == 3 and sys.argv[1] == "partial":
        key = sys.argv[2]
        if not c.execute(
            "select 1 from partial_stacks where digest=?", (key,)
        ).fetchone():
            raise ValueError("Unknown partial")
        doc = fb.read(DATA / (key + ".json"))
        if analyze(doc) != doc["result"]:
            raise ValueError("Partial replay changed")
        print("Reproduced partial", key)
    elif len(sys.argv) > 1:
        key = fb.resolve(sys.argv[1]).stem
        old = json.loads(
            c.execute("select doc from stacks where id=?", (key,)).fetchone()[0]
        )
        if fb.identity(fb.read(DATA / (old["digest"] + ".json"))) != old["digest"]:
            raise ValueError("Changed evidence")
        old_hash = old.pop("digest")
        if fb.identity(old) != old_hash:
            raise ValueError("Changed index")
        for k, v in analyze(fb.read(fb.resolve(key))).items():
            if k != "links" and old[k] != v:
                raise ValueError("Changed " + k)
        print("Reproduced stack", key)
    else:
        main(c)
