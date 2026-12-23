"""Freeze predictions for the same numbered bodies over three earlier observing seasons."""

import sys, json, time, fcntl
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from inputs import OUT, require, save, digest
import minor as m
import local_match as lm
import ephemeris_check as ep
from asteroid_audit import number


def predict():
    raw = (m.DIR / "audit.json").read_bytes()
    require(
        digest(raw)
        == "1969a5680d05f6132b7675aa182018a75886995fec4ac1308deb4fec75c1626c",
        "wrong bodies",
    )
    sample = json.loads(raw)
    ids = [a["numbers"][0] for a in sample]
    with np.load(m.DIR / "state.npz", allow_pickle=False) as z:
        center = float(z["center"])
        keys = z["ids"]
        indices = []
        for k in ids:
            code = (
                (
                    "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"[
                        int(k) // 10000
                    ]
                )
                + f"{int(k) % 10000:04d}"
            ).encode()
            require(number(code.decode()) == k, "designation")
            (i,) = np.flatnonzero(keys == code)
            indices.append(i)
        state = z["state"][indices].copy()
    require(all(a["site"] == ep.SITES["ZTF"][0] for a in sample), "site")
    result = [dict(site=a["site"], numbers=a["numbers"], samples=[]) for a in sample]
    for years in [1, 2, 3]:
        jd = 2461394.75 - years * 365.25
        obs = m.observer("ZTF", [jd])[0]
        m.integrate(state, center, obs[-1], 1, lm.LIB)
        center = obs[-1]
        xyz = lm.direction(state, obs, center)
        for a, (x, y, z) in zip(result, xyz, strict=True):
            a["samples"].insert(
                0,
                dict(
                    jd=jd,
                    ra=np.degrees(np.arctan2(y, x)) % 360,
                    dec=np.degrees(np.arcsin(z)),
                ),
            )
    save(OUT / "seasons.json", result)


def check(h):
    data = (OUT / "seasons.json").read_bytes()
    require(digest(data) == h, "unsealed")
    rows = []
    for a in json.loads(data):
        dest = OUT / ("season-" + a["numbers"][0] + ".json")
        if not dest.exists():
            with Path(ep.__file__).open("rb") as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                b = ep.fetch(ep.url_for(a))
                ep.evaluate(a, b)
                with dest.open("xb") as f:
                    f.write(b)
                time.sleep(2)
        doc = ep.evaluate(a, dest.read_bytes())
        rows.append(
            [
                doc["number"],
                *[round(x["arcsec"], 4) for x in reversed(doc["predictions"])],
                doc["jpl_sha256"],
            ]
        )
    save(OUT / "residuals.json", rows)
    print(np.percentile(np.array([r[1:4] for r in rows]), [50, 100], axis=0))


if __name__ == "__main__":
    if sys.argv[1] == "predict":
        predict()
    else:
        check(sys.argv[1])
