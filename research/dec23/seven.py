"""Independent, fixed-clock measurements on the seven flagged KBonus curves."""

import sys, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "kic22"), str(HERE.parents[1] / "engine")]
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import ndtr
from inputs import db, run, ROOT, S, KICS, cone, read, digest, require
from localize import fit_events, average
import vetting


def verified(item):
    p = ROOT / "raw" / item["sha256"]
    require(
        p.stat().st_size == item["bytes"] and digest(p.read_bytes()) == p.name,
        "raw digest",
    )
    return p


def photometry(path, r):
    with fits.open(path, memmap=False) as hd:
        a = vetting.samples(hd[1].data)
    p, e, d = r["period"], r["epoch"], r["hours"] / 24
    measures = []
    for q in np.unique(a[4]):
        t, f, _, noise, _ = a[:, a[4] == q]
        ps = []
        for epoch in [e, e + p / 2]:
            levels, floors, n = fit_events(t, f[:, None], noise[:, None], p, epoch, d)
            if len(n) < 3:
                ps.append(None)
                continue
            v, err = average(levels, floors)
            ps.append([len(n), round(v[0] * 1e6, 1), round(err[0] * 1e6, 1)])
        measures.append([int(q), *ps])

    def fold(i):
        rows = np.array([row[i] for row in measures if row[i]])
        if not len(rows):
            return None
        w = rows[:, 2] ** -2
        est = np.average(rows[:, 1], weights=w)
        return dict(
            quarters=len(rows),
            positive=int(sum(rows[:, 1] > 0)),
            events=int(sum(rows[:, 0])),
            depth=round(est, 2),
            se=round(1 / np.sqrt(sum(w)), 2),
            largest_weight=round(max(w) / sum(w), 3),
            median=round(np.median(rows[:, 1]), 2),
        )

    return dict(primary=fold(1), half=fold(2), quarters=measures)


def position(row, year):
    dec = float(row["dec"])
    dt = (year - 2016) / 3600000
    return (
        float(row["ra"]) + dt * float(row["pmra"] or 0) / np.cos(np.deg2rad(dec)),
        dec + dt * float(row["pmdec"] or 0),
    )


def pixel(item, r, stars):
    path = verified(item)
    with fits.open(path, memmap=False) as hd:
        head = hd[0].header
        a = hd[1].data
        require(
            str(head["KEPLERID"]) == str(r["original_target"])
            and hd[1].header["BJDREFI"] == 2454833,
            "TPF identifier",
        )
        q = int(head["QUARTER"])
        w = WCS(hd[2].header)
        ok = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
        t = a["TIME"][ok].astype(float)
        y = a["FLUX"][ok].astype(float)
        err = a["FLUX_ERR"][ok].astype(float)
        valid = np.all(np.isfinite(y + err) & (err > 0), 0)
        xy = np.column_stack(np.nonzero(valid))[:, ::-1]
        levels, floors, n = fit_events(
            t, y[:, valid], err[:, valid], r["period"], r["epoch"], r["hours"] / 24
        )
        obs = dict(q=q, events=len(n), digest=path.name, usable=False)
        if len(n) < 3 or len(xy) < 5:
            return obs
        values, s = average(levels, floors)
        loc = w.all_world2pix(
            [position(star, 2000 + (np.median(t) + 3288) / 365.25) for star in stars], 0
        )
        motion = np.array([np.nanmedian(a[k][ok]) for k in ("POS_CORR1", "POS_CORR2")])
        loc += np.nan_to_num(motion)
        offsets = xy[None, :, :] - loc[:, None, :]
        centers = np.linalg.norm(offsets, axis=2).min(axis=1)
        # Restrict to plausible sampled positions. Keep a missing target unresolved.
        if centers[0] > 1.5:
            return obs
        obs.update(usable=True, models=[])
        for sigma in [0.55, 0.75, 0.95]:
            g = np.prod(
                ndtr((offsets + 0.5) / sigma) - ndtr((offsets - 0.5) / sigma), axis=2
            )
            z = g / s
            base = 1 / s
            z -= np.outer(z @ base / (base @ base), base)
            power = np.linalg.norm(z, axis=1)
            score = (z @ (values / s)) / np.maximum(power, 1e-12)
            scores = {
                star["source_id"]: round(float(score[j]), 3)
                for j, star in enumerate(stars)
                if centers[j] <= 1.5 and power[j] > 0
            }
            obs["models"].append(scores)
        return obs


def rank(rows, tgt):
    valid = [x for x in rows if x["usable"]]
    if not valid:
        return []
    out = []
    for i in range(3):
        maps = [v["models"][i] for v in valid]
        candidates = set.intersection(*(set(m) for m in maps))
        score = lambda key: sum(max(m[key], 0) ** 2 for m in maps)
        best = max(sorted(candidates), key=score)
        out.append(
            dict(
                best=best,
                delta=round(score(best) - score(tgt), 2),
                n=len(maps),
                wins=sum(m[best] > m[tgt] for m in maps),
            )
        )
    return out


def investigate(c, k):
    h, d = run(c, k)
    r = d["result"]
    tgt = r["gaia"].split()[-1]
    check = c.execute(
        "select digest from checks where id=? and kind='pixel'", (h,)
    ).fetchone()[0]
    packet = read(S / (check + ".json"))
    require(packet["run"] == h and str(r["kic"]) == k, "check identity")
    gh, stars = cone("k" + k, r["ra"], r["dec"], 0.012)
    stars.sort(key=lambda x: x["source_id"] != tgt)
    require(stars[0]["source_id"] == tgt, "missing target")
    maps = [
        pixel(v, r, stars) for l, v in packet["inputs"].items() if l.startswith("tpf")
    ]
    q = photometry(verified(d["inputs"]["curve"]), r)
    visits = c.execute("select digest from visits where kic=?", (k,)).fetchone()
    v = read(S / "watch" / (visits[0] + ".json"))
    lab = c.execute(
        "select digest from lab_result where target=? and lane='Kepler'", ("KIC " + k,)
    ).fetchone()
    e = read(S / "lab" / (lab[0] + ".json"))["evidence"]
    require(e["run"] == h, "draft mismatch")
    pre = e["prefilter"]
    return dict(
        kic=k,
        run=h,
        period=r["period"],
        epoch=r["epoch"],
        hours=r["hours"],
        target=tgt,
        gaia_sha=gh,
        screen_hold=r["holdout"],
        raw=q,
        pixels=maps,
        ranks=rank(maps, tgt),
        catalogue=e["catalogues"],
        holds=e["blockers"],
        vet=e["vetting"]["secondary"],
        models=(e["models"] or {}).get("result", {}).get("holds"),
        offsets=pre["offsets"],
        vsx=pre["records"].get("VSX", {}).get("value"),
        ruwe=pre["records"].get("Gaia", {}).get("value", {}).get("ruwe"),
        tests=v["result"]["tests"] if v["info"].get("run") == h else None,
        visit=visits[0],
        packet=check,
        lab=lab[0],
        promoted=False,
    )


if __name__ == "__main__":
    with db() as c:
        for k in KICS:
            a = investigate(c, k)
            print(json.dumps(a, sort_keys=True, allow_nan=False), flush=True)
