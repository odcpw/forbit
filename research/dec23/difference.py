"""Fixed-clock TESS differential photometry without dividing by fitted source flux."""

import io, json, sys, zipfile
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import ndtr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from inputs import OUT, ROOT, S, fields, save, read, require
from seven import position, photometry, verified, cone


def losses(item, x, stars):
    raw = fields.cutouts.read_digest(ROOT / "raw" / item["sha256"])
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        (part,) = z.infolist()
        require(part.file_size < 50 * 2**20, "size")
        data = z.read(part)
    with fits.open(io.BytesIO(data)) as hd:
        a = hd[1].data
        b = hd[1].header
        dt = b["TIMEDEL"]
        t = a["TIME"].astype(float) + b["BJDREFI"] - 2454833
        y = a["FLUX"].astype(float)
        err = a["FLUX_ERR"].astype(float)
        good = (a["QUALITY"] == 0) & np.isfinite(t)
        t, y, err = t[good], y[good], err[good]
        wcs = WCS(hd[2].header)
        sec = int(hd[0].header["SECTOR"])
        require(b["TUNIT5"] == b["TUNIT6"] == "e-/s" and 0 < dt < 0.03, "units")
    if len(t) < 100:
        return []
    ok = (np.isfinite(y + err) & (err > 0)).mean(axis=0) > 0.98
    good = (np.isfinite(y[:, ok] + err[:, ok]) & (err[:, ok] > 0)).all(1)
    if ok.sum() < 25 or good.sum() < 100:
        return []
    t = t[good]
    yy, xx = np.nonzero(ok)
    pixels = np.c_[xx, yy]
    u = y[good][:, ok]
    s = np.median(err[good][:, ok], axis=0)
    positions = wcs.all_world2pix(
        [position(r, 2009 + np.median(t) / 365.25) for r in stars], 0
    )
    # Keep a single strongest catalogue competitor and the target. Never
    # interpret the fitted coefficient as uncontaminated relative depth.
    delta = pixels[:, None, :] - positions[None, :, :]
    weights = []
    for sigma in [0.62, 0.74, 0.86]:
        profiles = np.prod(
            ndtr((delta + 0.5) / sigma) - ndtr((delta - 0.5) / sigma), axis=-1
        )
        A = np.c_[profiles, np.ones(len(s)), xx - 4, yy - 4] / s[:, None]
        if np.linalg.cond(A / np.linalg.norm(A, axis=0)) > 100:
            return []
        weights.append(np.linalg.pinv(A)[:2] / s)
    p = x["period"]
    d = x["hours"] / 24
    cycle = np.rint((t - x["epoch"]) / p)
    offset = t - x["epoch"] - cycle * p
    out = []
    for k in np.unique(cycle):
        sel = (cycle == k) & (abs(offset) < 3 * d)
        h = offset[sel] / d
        if min(sum(h < -0.85), sum(h > 0.85)) < 2:
            continue
        template = np.clip((0.5 * (d + dt) - abs(offset[sel])) / dt, 0, 1)
        if template.sum() < 1.25:
            continue
        row = np.linalg.pinv(np.c_[np.ones(len(h)), h, -template])[2]
        diff = row @ u[sel]
        loss = np.array(weights) @ diff
        floors = np.linalg.norm(row) * np.linalg.norm(np.array(weights) * s, axis=2)
        out.append((sec, int(k), loss, floors))
    return out


def examine(x):
    h = x["kic"]
    doc = read(ROOT / "runs" / (x["run"] + ".json"))
    r = doc["result"]
    if h == "12417854":
        r = dict(r, period=x["period"] / 3)
        return dict(
            kic=h,
            days=r["period"],
            fold=photometry(verified(doc["inputs"]["curve"]), r),
        )
    v = read(S / "watch" / (x["visit"] + ".json"))
    require(v["info"]["run"] == x["run"], "identity")
    sha, stars = cone("k" + h, r["ra"], r["dec"], 0.012)
    require(sha == x["gaia_sha"], "cone")
    stars = sorted(
        stars,
        key=lambda r: (r["source_id"] != x["target"], float(r["phot_g_mean_mag"])),
    )[:2]
    rows = []
    for l, item in v["inputs"].items():
        if l.startswith("cut"):
            rows += losses(item, x, stars)
    require(len(rows) == len(set(q[1] for q in rows)) and len(rows) >= 4, "events")
    levels = np.array([q[2] for q in rows])
    floors = np.array([q[3] for q in rows])
    # Show event median and scatter, keep sector-level instability visible.
    from seven import average

    level, err = average(levels, floors)
    sectors = np.array([q[0] for q in rows])
    per_sector = np.array(
        [np.median(levels[sectors == s], 0) for s in np.unique(sectors)]
    )
    return dict(
        kic=h,
        events=len(rows),
        sectors=len(per_sector),
        bright_neighbor=stars[1]["source_id"],
        loss=level.round(3).tolist(),
        se=err.round(3).tolist(),
        sector_medians=per_sector.round(3).tolist(),
        positive_sectors=(per_sector > 0).sum(0).tolist(),
    )


if __name__ == "__main__":
    rows = [
        examine(json.loads(line))
        for line in (OUT / "seven.ndjson").read_text().splitlines()
        if json.loads(line)["kic"] in ["5989574", "12417854"]
    ]
    save(OUT / "difference.json", rows)
    for x in rows:
        print({k: v for k, v in x.items() if k != "sector_medians"})
