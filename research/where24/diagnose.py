"""After unblinding only. Check detector footprint and measure leakage into control frequencies."""

import io
from pathlib import Path
import sys

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from capture import encode, path, read, require, sha, unpack
from footprint import check_header
from localize import ORDERS, response


def ablate(data, meta, rates, truth):
    t = data["TIME"].astype(float)
    mask = np.flatnonzero((data["QUALITY"] == 0) & np.isfinite(t))
    require(sha(mask.astype("<i4").tobytes()) == meta["rows"], "row drift")
    t = t[mask]
    pixels = data["FLUX"][mask].astype(float).reshape(len(t), -1)
    weights = np.stack([response(np.array(p), 0.78) for p in meta["positions"]])
    curve = pixels @ weights.T
    u = (t - (t.min() + t.max()) / 2) / np.ptp(t)
    trend = np.column_stack([u**i * m for m in [u < 0, u >= 0] for i in range(4)])

    def waves(rate):
        phase = 2 * np.pi * (t[:, None] - 1500) * rate * ORDERS
        return np.column_stack((np.cos(phase), np.sin(phase)))

    def fit(rate, target):
        harmonics = waves(rate)
        coef = np.linalg.lstsq(
            np.column_stack((harmonics, trend)), target, rcond=1e-10
        )[0][:8]
        return coef, harmonics @ coef

    _, model = fit(rates[0], curve)
    both = np.column_stack((curve, curve - model))
    powers = np.stack([(fit(rate, both)[0] ** 2).sum(0) for rate in rates[1:]]).reshape(
        -1, 2, 2
    )
    hits = powers[:, :, truth] > powers[:, :, 1 - truth]
    return dict(
        placebo_powers=powers[0].tolist(),
        placebo_agrees=hits[0].tolist(),
        all16_agree=hits.sum(axis=0).tolist(),
    )


def run(folder):
    pred = (HERE / "predictions.json").read_bytes()
    require(
        sha(pred) == (HERE / "predictions.sha256").read_text().strip(),
        "predictions changed",
    )
    rows = []
    for p, obs, key in zip(
        read(HERE / "predictions.json")["rows"],
        read(HERE / "coverage.json")["rows"],
        read(HERE / "key.json"),
        strict=True,
    ):
        require(p["field"] == obs["field"] == key["field"], "field")
        source = key["source"]
        item = dict(field=p["field"], visits=[])
        for v in obs["visits"]:
            if v["state"] != "ready":
                item["visits"].append(None)
                continue
            raw = unpack(path(folder, p, v["sector"]).read_bytes())
            require(sha(raw) == v["product"], "changed product")
            with fits.open(io.BytesIO(raw)) as f:
                stamp = check_header(f[1].header)
                stamp.pop("full_imaging")
                item["visits"].append(stamp)
                if p["status"] == "scored" and v == obs["visits"][1]:
                    item["later"] = ablate(f[1].data, v, p["frequencies"], source)
                    np.testing.assert_allclose(
                        item["later"]["placebo_powers"][0],
                        p["placebo"]["second_power"][1],
                        rtol=1e-7,
                        atol=1e-9,
                    )
        if "real" in p:
            real = p["real"]
            a = real["first_power"][1][source]
            b = real["second_power"][1][source]
            j = real["gain"][1][source]
            item.update(
                gaia_joint=j,
                other_joint=real["gain"][1][1 - source],
                cosine=(j + 0.5 * (a + b)) / (2 * (a * b) ** 0.5) if a * b else None,
            )
        rows.append(item)
    return dict(rows=rows, predictions=sha(pred), post_hoc=True)


if __name__ == "__main__":
    sys.stdout.buffer.write(encode(run(Path(sys.argv[1]))))
