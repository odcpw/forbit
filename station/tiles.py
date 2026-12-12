"""Photometry from partial TICA frames. These are exploratory screens only."""

import fcntl
import hashlib
import json
import shutil
import time
import traceback
import zlib

import numpy as np
from astropy.timeseries import BoxLeastSquares
from astropy.wcs import WCS
from common import DATA, HERE, ROOT, archive_sources, connect, fb, sha, utc, write_json
from scipy.ndimage import median_filter
from tica import CACHE, SIZE, decode, peaks, request, setup, status

REPORTS = DATA / "tiles"


def init(c):
    setup(c)
    REPORTS.mkdir(exist_ok=True)
    c.executescript("""
    CREATE TABLE IF NOT EXISTS tile_ref(
      sector INTEGER,cam INTEGER,ccd INTEGER,digest TEXT,sky TEXT,
      PRIMARY KEY(sector,cam,ccd));

    """)


def measure(c, row):
    key = tuple(row)[:3]
    digest = row["digest"]
    path = CACHE / digest
    # A lost range may be fetched again only if its recorded hash agrees.
    raw = path.read_bytes() if path.exists() else request(row["url"], SIZE)[0]
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("Damaged TICA strip")
    h, image = decode(raw, *key[1:], row["cadence"])
    w = WCS(h, fix=False)
    ref = c.execute(
        "select sky from tile_ref where sector=? and cam=? and ccd=?", key
    ).fetchone()
    if not ref:
        xy = peaks(image)
        # Keep a stable sky position across downlinks, including subpixel drift.
        sky = w.all_pix2world(xy, 0)
        with c:
            c.execute(
                "insert into tile_ref values(?,?,?,?,?)",
                (*key, digest, json.dumps(sky.tolist(), allow_nan=False)),
            )
    else:
        sky = np.array(json.loads(ref[0]))
    xy = w.all_world2pix(sky, 0, quiet=True)
    good = (xy[:, 0] > 50) & (xy[:, 0] < 2085) & (xy[:, 1] > 5) & (xy[:, 1] < 74)
    flux = np.full((len(xy), 2), np.nan, dtype="<f4")
    if good.any():
        x, y = xy[good].T
        dy, dx = np.mgrid[-5:6, -5:6].reshape(2, -1)
        u = np.rint(x).astype(int)[:, None] + dx
        v = np.rint(y).astype(int)[:, None] + dy
        radius = np.hypot(u - x[:, None], v - y[:, None])
        samples = image[v, u]
        sky_level = np.nanmedian(
            np.where((radius >= 3.4) & (radius <= 5), samples, np.nan), axis=1
        )
        for col, aperture in enumerate((1.5, 2.25)):
            weight = np.clip(aperture + 0.5 - radius, 0, 1)
            active = weight > 0
            vals = np.where(active, (samples - sky_level[:, None]) * weight, 0.0)
            valid = np.all(np.isfinite(samples) | ~active, axis=1) & np.isfinite(
                sky_level
            )
            flux[good, col] = np.where(valid, np.sum(vals, axis=1), np.nan)
    with c:
        c.execute(
            "insert or ignore into photometry values(?,?,?)",
            (digest, h["MIDTJD"], zlib.compress(flux.tobytes())),
        )


def normalized(f):
    f = np.where((f > 0) & np.isfinite(f), f, np.nan)
    # Divide out camera-wide variations using the ensemble before detrending.
    with np.errstate(invalid="ignore", divide="ignore"):
        mask = np.isfinite(f).any(axis=(0, 2))
        f[:, mask] /= np.nanmedian(f[:, mask], axis=0)
        usable = np.isfinite(f).any(axis=(1, 2))
        f[usable] /= np.nanmedian(f[usable], axis=1)[:, None, :]
        return f


def vet(t, y, noise, periods):
    # A CPU fit to the unbinned samples. Reject single-event aliases,
    # inconsistent depths and dips absent from the second aperture.
    model = BoxLeastSquares(t, y[:, 0], dy=noise)
    fit = model.power(periods, [0.05, 0.08, 0.11, 0.15], objective="snr")
    k = fit.power.argmax()
    if not np.isfinite(fit.power[k]) or fit.power[k] < 8:
        return
    p, d, epoch = map(float, (fit.period[k], fit.duration[k], fit.transit_time[k]))
    if d > p * 0.2:
        return
    cycle = np.rint((t - epoch) / p)
    inside = abs(t - epoch - cycle * p) < d / 2
    if inside.sum() < 6 or inside.mean() > 0.23:
        return
    base = np.median(y[~inside], axis=0)
    depths = base - np.median(y[inside], axis=0)
    if not (0 < depths[0] < 0.1 and 0.45 < depths[1] / depths[0] < 1.8):
        return
    events = []
    for i in np.unique(cycle[inside]):
        local = inside & (cycle == i)
        if local.sum() >= 2 and np.all(base - np.median(y[local], axis=0) > 0):
            events.append(float(epoch + i * p))
    if len(events) < 3:
        return
    return dict(
        period=p,
        depth_ppm=round(float(depths[0] * 1e6)),
        hours=d * 24,
        epoch=epoch,
        events=events,
        snr=round(float(fit.power[k]), 2),
    )


def search(t, flux, sky):
    import gpu

    # TICA timestamps stay in spacecraft TJD. Timing claims require a
    # barycentric follow-up on complete, higher cadence mission products.
    curves = normalized(flux)
    grid = np.geomspace(0.65, min(12, np.ptp(t) / 2.2), 4096)
    screened = 0
    leads = []
    for i, f in enumerate(curves.transpose(1, 0, 2)):
        use = np.isfinite(f).all(axis=1) & (f > 0).all(axis=1)
        if use.sum() < 48 or use.mean() < 0.8 or np.ptp(t[use]) < 3:
            continue
        tx, y = t[use], f[use]
        dt = np.median(np.diff(tx))
        width = min(151, max(9, round(1.3 / dt) | 1))
        y = y / median_filter(y, (width, 1), mode="nearest")
        noise = 1.4826 * np.median(abs(y[:, 0] - np.median(y[:, 0])))
        if not 1e-5 < noise < 0.04:
            continue
        use = (abs(y[:, 0] - 1) < max(0.12, noise * 10)) & (abs(y[:, 1] - 1) < 0.2)
        tx, y = tx[use], y[use]
        if len(tx) < 48:
            continue
        power, _ = gpu.spectrum(
            (tx, y[:, 0], np.full(len(tx), noise)), grid, fixed=True
        )
        screened += 1
        if power.max() < 7.5:
            continue
        picks = []
        for _ in range(4):
            j = int(power.argmax())
            picks.extend(range(max(0, j - 3), min(len(grid), j + 4)))
            power[abs(grid / grid[j] - 1) < 0.01] = 0
        result = vet(tx, y, noise, grid[sorted(set(picks))])
        if result:
            leads.append(dict(index=i, ra=sky[i][0], dec=sky[i][1], **result))
    return dict(
        stars=screened, periods=len(grid), leads=sorted(leads, key=lambda r: -r["snr"])
    )


def inputs(c, digests):
    rows = [
        c.execute("select tjd,flux from photometry where digest=?", (d,)).fetchone()
        for d in digests
    ]
    t = np.array([r[0] for r in rows])
    a = np.stack(
        [np.frombuffer(zlib.decompress(r[1]), dtype="<f4").reshape(-1, 2) for r in rows]
    ).astype(float)
    if np.any(np.diff(t) <= 0):
        raise ValueError("Overlapping cadence times")
    return t, a, hashlib.sha256(t.tobytes() + a.tobytes()).hexdigest()


def sources():
    return {p: sha(HERE / p) for p in ("tiles.py", "tica.py", "gpu.py", "fold.cu")}


def analyze(c, key, rows):
    ref = c.execute(
        "select * from tile_ref where sector=? and cam=? and ccd=?", key
    ).fetchone()
    sky = json.loads(ref["sky"])
    frames = [dict(r) for r in rows]
    t, a, checksum = inputs(c, [r["digest"] for r in rows])
    start = time.monotonic()
    result = search(t, a, sky)
    doc = dict(
        stamp=utc(),
        sector=key[0],
        cam=key[1],
        ccd=key[2],
        reference=ref["digest"],
        sky=sky,
        inputs=frames,
        flux_sha256=checksum,
        result=result,
        versions=fb.versions(),
        source=sources(),
        seconds=round(time.monotonic() - start, 3),
    )
    archive_sources([HERE / name for name in doc["source"]])
    digest = fb.identity(doc)
    write_json(REPORTS / (digest + ".json"), doc)
    summary = dict(
        seconds=doc["seconds"],
        start=frames[0]["observed"],
        positions=len(sky),
        ra=sky[0][0],
        dec=sky[0][1],
        **result,
    )
    with c:
        c.execute(
            "insert into tile_runs values(?,?,?,?,?,?,?,?,?)",
            (
                digest,
                *key,
                doc["stamp"],
                frames[-1]["observed"],
                len(t),
                result["stars"],
                json.dumps(summary, allow_nan=False),
            ),
        )
    print(
        "screened",
        digest,
        key,
        len(t),
        result["stars"],
        "curves",
        len(result["leads"]),
        "leads",
        doc["seconds"],
        "s",
    )


def verify(c, digest):
    doc = fb.read(REPORTS / (digest + ".json"))
    if (
        digest != fb.identity(doc)
        or doc["versions"] != fb.versions()
        or any(
            sha(DATA / "versions" / fb.identity(doc["source"]) / name) != value
            for name, value in doc["source"].items()
        )
    ):
        raise ValueError("TICA report, software or dependencies changed")
    if doc["source"] != sources():
        print("Comparing archived measurements with current code")
    t, a, checksum = inputs(c, [r["digest"] for r in doc["inputs"]])
    if checksum != doc["flux_sha256"] or search(t, a, doc["sky"]) != doc["result"]:
        raise ValueError("Photometry or screen changed")
    print("Verified saved TICA photometry and GPU/CPU search", digest)


_strip_retry = {}
_group_retry = {}


def process(c):
    now = time.time()
    rows = c.execute(
        """select s.* from strips s left join photometry p using(digest)
        where targets>0 and p.digest is null order by fetched limit 256""",
    ).fetchall()
    for row in rows:
        digest = row["digest"]
        if _strip_retry.get(digest, 0) > now:
            continue
        try:
            measure(c, row)
            _strip_retry.pop(digest, None)
        except Exception:
            traceback.print_exc()
            _strip_retry[digest] = time.time() + 3600
    for group in c.execute("""select sector,cam,ccd,count(*) as n,max(observed) as latest,max(fetched) as changed
            from strips join photometry using(digest) where sector=(select max(sector) from strips)
            group by sector,cam,ccd having n>=56 and max(tjd)-min(tjd)>3 order by latest desc,n desc""").fetchall():
        key = tuple(group)[:3]
        if _group_retry.get(key, 0) > now:
            continue
        prev = c.execute(
            "select frames,observed from tile_runs where sector=? and cam=? and ccd=? order by stamp desc limit 1",
            key,
        ).fetchone()
        if prev:
            delta = group["n"] - prev[0]
            if delta <= 0 or (
                delta < max(32, prev[0] // 2)
                and group["changed"] > utc(time.time() - 150)
                and (group["latest"] == prev[1] or delta < 12)
            ):
                continue
        rows = c.execute(
            """select cadence,url,digest,observed,modified,fetched from strips join photometry using(digest)
            where sector=? and cam=? and ccd=? order by tjd""",
            key,
        ).fetchall()
        try:
            analyze(c, key, rows)
            _group_retry.pop(key, None)
            break
        except Exception:
            traceback.print_exc()
            _group_retry[key] = time.time() + 1800


def main():
    lock = (DATA / "tiles.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    c = connect()
    init(c)
    while True:
        try:
            if shutil.disk_usage(ROOT).free < 120 * 2**30:
                raise OSError("Disk reserve")
            process(c)
            status(c, "Photometry", dict(phase="Watching pixels"))
            time.sleep(10)
        except Exception as e:
            traceback.print_exc()
            status(c, "Photometry", error=e)
            time.sleep(90)


if __name__ == "__main__":
    main()
