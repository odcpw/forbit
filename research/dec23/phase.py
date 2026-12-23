"""Diagnostic only. Compare a selected Kepler clock to shifted clocks on other rolls."""

import sys, json
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import ndtr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from inputs import OUT, S, ROOT, require, save, read, cone
from seven import verified, position, fit_events, average


def compare(item, r, stars, phases):
    with fits.open(verified(item), memmap=False) as hd:
        a = hd[1].data
        q = int(hd[0].header["QUARTER"])
        if q % 4 == 1:
            return
        require(str(hd[0].header["KEPLERID"]) == str(r["original_target"]), "aperture")
        ok = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
        t = a["TIME"][ok].astype(float)
        y, err = [a[k][ok].astype(float) for k in ["FLUX", "FLUX_ERR"]]
        mask = (np.isfinite(y + err) & (err > 0)).all(0)
        y, err = y[:, mask], err[:, mask]
        xy = np.column_stack(np.nonzero(mask))[:, ::-1]
        pos = WCS(hd[2].header).all_world2pix(
            [position(s, 2009 + np.median(t) / 365.25) for s in stars], 0
        )
        pos += np.nan_to_num(
            [np.nanmedian(a[k][ok]) for k in ["POS_CORR1", "POS_CORR2"]]
        )
    delta = xy[None, :, :] - pos[:, None, :]
    keep = np.linalg.norm(delta, axis=-1).min(1) <= 1.5
    require(keep[0] and keep.sum() > 1, "sampled positions")
    diff = delta[keep]
    templates = [
        np.prod(ndtr((diff + 0.5) / s) - ndtr((diff - 0.5) / s), axis=-1)
        for s in [0.55, 0.75, 0.95]
    ]
    rows = []
    for ph in phases:
        levels, floors, n = fit_events(
            t, y, err, r["period"], r["epoch"] + ph * r["period"], r["hours"] / 24
        )
        if len(n) < 3:
            rows.append(None)
            continue
        values, s = average(levels, floors)
        base = 1 / s
        losses = []
        for prf in templates:
            z = prf / s
            z -= np.outer(z @ base / (base @ base), base)
            score = (z @ (values / s)) / np.maximum(np.linalg.norm(z, axis=1), 1e-12)
            losses.append((score[0], max(score[1:])))
        rows.append(losses)
    return q, rows


def main():
    docs = [json.loads(l) for l in (OUT / "seven.ndjson").read_text().splitlines()]
    (x,) = [d for d in docs if d["kic"] == "5989574"]
    r = read(ROOT / "runs" / (x["run"] + ".json"))["result"]
    sha, stars = cone("k5989574", r["ra"], r["dec"], 0.012)
    require(sha == x["gaia_sha"], "cone")
    stars.sort(key=lambda s: s["source_id"] != x["target"])
    packet = read(S / (x["packet"] + ".json"))
    phases = np.r_[0, np.arange(2, 119) / 120]
    jobs = [
        compare(item, r, stars, phases)
        for k, item in packet["inputs"].items()
        if k.startswith("tpf")
    ]
    qs = dict(j for j in jobs if j)
    require(sorted(qs) == [11, 12, 14], "rolls")
    output = []
    for j, ph in enumerate(phases):
        if any(q[j] is None for q in qs.values()):
            continue
        z = np.asarray([q[j] for q in qs.values()])
        # Equal weight per quarter. Minimum across three PSF widths.
        loss = z[:, :, 0]
        margins = loss - z[:, :, 1]
        output.append(
            [
                round(float(ph), 7),
                round(float(loss.mean(0).min()), 4),
                round(float(margins.mean(0).min()), 4),
            ]
        )
    require(output[0][0] == 0 and len(output) > 1, "empty")
    save(OUT / "phase.json", output)
    v = np.array(output)
    print(
        "on phase",
        output[0],
        "other phases >= observed",
        np.sum(v[1:, 1:] >= v[0, 1:], 0),
        "max control",
        v[1:, 1:].max(0),
        "half",
        v[v[:, 0] == 0.5],
    )


if __name__ == "__main__":
    main()
