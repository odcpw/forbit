"""Does an eclipse at a catalogue harmonic fall on the proposed Kepler star?"""

import sys
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.special import ndtr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dec23"))
from inputs import db, read, ROOT, S, OUT, require, cone, save
from seven import pixel, verified, position

RUNS = {
    "6431543": (
        "02b7c128abd3b48e9afb3deaa04d06ac3a42e0898e8475ae8ea06da65e20adc4",
        "6431545",
        0.3168339,
    ),
    "9899216": (
        "23d3a3a41468cae603771fca713095adada0dae45d11a102b37921bbf34d6009",
        "9899216",
        10.9158489,
    ),
}


def periodic_image(item, period, stars):
    # No proposed transit epoch or depth enters this fit. Extract the spatial
    # pattern of the first two catalogue harmonics after removing slow drift.
    with fits.open(verified(item), memmap=False) as hd:
        data = hd[1].data
        ok = (data["QUALITY"] == 0) & np.isfinite(data["TIME"])
        t = data["TIME"][ok].astype(float)
        flux, noise = [data[key][ok].astype(float) for key in ["FLUX", "FLUX_ERR"]]
        valid = np.all(np.isfinite(flux + noise) & (noise > 0), 0)
        y = flux[:, valid]
        err = np.median(noise[:, valid], axis=0)
        xy = np.column_stack(np.nonzero(valid))[:, ::-1]
        pos = WCS(hd[2].header).all_world2pix(
            [position(star, 2009 + np.median(t) / 365.25) for star in stars], 0
        )
        pos += np.nan_to_num(
            [np.nanmedian(data[key][ok]) for key in ["POS_CORR1", "POS_CORR2"]]
        )
    require(len(t) > 100 and len(xy) > 4, "insufficient stamp")
    knots = np.arange(t.min() + 15, t.max(), 15)
    trend = np.c_[np.ones(len(t)), t - t.mean(), np.maximum(0, t[:, None] - knots)]
    q = np.linalg.qr(trend, mode="reduced")[0]
    phase = (2 * np.pi / period) * t[:, None] * [1, 2]
    h = np.c_[np.cos(phase), np.sin(phase)]
    a = h - q @ (q.T @ h)
    u = np.linalg.qr(a, mode="reduced")[0]
    spatial = (u.T @ y) / err
    delta = xy[None, :, :] - pos[:, None, :]
    sky = 1 / err
    sky = sky / np.linalg.norm(sky)
    spatial -= (spatial @ sky)[:, None] * sky
    out = []
    for width in [0.55, 0.75, 0.95]:
        z = (
            np.prod(ndtr((delta + 0.5) / width) - ndtr((delta - 0.5) / width), axis=-1)
            / err
        )
        z -= (z @ sky)[:, None] * sky
        norm = np.linalg.norm(z, axis=1)
        scores = np.linalg.norm(spatial @ z.T, axis=0) ** 2 / (
            np.maximum(norm, 1e-12) ** 2 * np.sum(spatial**2)
        )
        out.append(
            {
                s["source_id"]: round(float(scores[i]), 5)
                for i, s in enumerate(stars)
                if np.linalg.norm(delta[i], axis=-1).min() <= 1.5 and norm[i] > 0
            }
        )
    return out


def check(c, k, run, host, period):
    d = read(ROOT / "runs" / (run + ".json"))
    r = d["result"]
    require(str(r["kic"]) == k and str(r["original_target"]) == host, "identity")
    tgt = r["gaia"].split()[-1]
    other = (
        c.execute("select gaia from coverage where kic=?", (host,))
        .fetchone()[0]
        .split()[-1]
    )
    (h,) = c.execute(
        "select digest from checks where id=? and kind='pixel'", (run,)
    ).fetchone()
    packet = read(S / (h + ".json"))
    require(packet["run"] == run, "wrong images")
    gh, stars = cone("bin" + k, r["ra"], r["dec"], 0.012)
    stars.sort(key=lambda x: x["source_id"] != tgt)
    require(
        stars[0]["source_id"] == tgt and any(s["source_id"] == other for s in stars),
        "Gaia",
    )

    def evidence(score):
        best = max(score, key=score.get)
        return dict(
            target=score.get(tgt),
            binary=score.get(other),
            winner="target" if best == tgt else "binary" if best == other else "other",
        )

    quarters = []
    for key, item in packet["inputs"].items():
        if not key.startswith("tpf"):
            continue
        raw = pixel(item, r, stars)
        cat = periodic_image(item, period, stars)
        quarters.append(
            dict(
                q=raw["q"],
                events=raw["events"],
                image=item["sha256"],
                catalogue=[evidence(x) for x in cat],
                candidate=[evidence(x) for x in raw.get("models", [])],
            )
        )
    return dict(
        kic=k,
        eb=host,
        run=run,
        packet=h,
        gaia=gh,
        period=r["period"],
        published=period,
        ratio=r["period"] / period,
        quarters=quarters,
    )


if __name__ == "__main__":
    with db() as c:
        rows = [check(c, k, *v) for k, v in RUNS.items()]
    save(OUT / "binaries.json", rows)
    for row in rows:
        print(row["kic"], row["ratio"])
        for q in row["quarters"]:
            print(q["q"], q["events"], q["catalogue"][1], q["candidate"][1:2])
