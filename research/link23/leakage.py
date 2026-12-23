"""Can the neighbour predict the apparent events without using their pixels?"""

import numpy as np
from astropy.io import fits
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from binaries import RUNS, ROOT, S, OUT, read, save, verified, require
from seven import fit_events


def predict(item, r, binary):
    with fits.open(verified(item), memmap=False) as hd:
        q = int(hd[0].header["QUARTER"])
        require(
            str(hd[0].header["KEPLERID"]) == str(r["original_target"])
            and hd[1].header["BJDREFI"] == 2454833,
            "target or epoch",
        )
        a = hd[1].data
        ok = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
        t, y, err = [a[k][ok].astype(float) for k in ("TIME", "FLUX", "FLUX_ERR")]
        keep = np.all(np.isfinite(y + err) & (err > 0), axis=0)
        y, err = y[:, keep], err[:, keep]
    p, e, d = r["period"], r["epoch"], r["hours"] / 24
    n = np.rint((t - e) / p).astype(int)
    out = abs(t - e - p * n) > d + 0.0204336
    knots = np.arange(t.min() + 15, t.max(), 15)
    trend = np.c_[np.ones(len(t)), t - t.mean(), np.maximum(0, t[:, None] - knots)]
    phase = t[:, None] * (2 * np.pi / binary) * np.arange(1, 5)
    periodic = np.c_[np.sin(phase), np.cos(phase)]
    design = np.c_[trend, periodic]
    prediction = np.empty_like(y)
    for fold in (0, 1):
        test = n % 2 == fold
        train = ~test & out
        beta, _, _, _ = np.linalg.lstsq(design[train], y[train], rcond=None)
        # Project only the periodic coefficients. Spline columns at a
        # quarter boundary can be rank deficient. Check the periodic span.
        block = design[train]
        require(
            np.linalg.matrix_rank(block) == np.linalg.matrix_rank(trend[train]) + 8,
            "unresolved harmonics",
        )
        prediction[test] = periodic[test] @ beta[-8:]
    actual, floors, events = fit_events(t, y, err, p, e, d)
    model, _, check = fit_events(t, prediction, err, p, e, d)
    require(len(events) > 2 and np.array_equal(check, events), "event alignment")
    # Apply the same linear local measurement to both images, then remove
    # an arbitrary flat sky from each event. No fitted scale or sign.
    w = 1 / floors
    sky = w / np.linalg.norm(w, axis=1)[:, None]

    def project(x):
        z = x * w
        return z - sky * (z * sky).sum(1)[:, None]

    a, b = project(actual), project(model)

    def power(x):
        return np.sum(x * x)

    return dict(
        q=q,
        events=len(events),
        image=item["sha256"],
        residual_fraction=round(float(power(a - b) / power(a)), 6),
        stacked_residual_fraction=round(
            float(power((a - b).mean(0)) / power(a.mean(0))), 6
        ),
        cosine=round(float(np.sum(a * b) / np.sqrt(power(a) * power(b))), 6),
    )


if __name__ == "__main__":
    import json
    import hashlib

    raw = (Path(__file__).resolve().parent / "binaries.json").read_bytes()
    require(
        hashlib.sha256(raw).hexdigest()
        == next(
            line.split()[0]
            for line in Path(__file__)
            .with_name("seals.sha256")
            .read_text()
            .splitlines()
            if line.endswith(" binaries")
        ),
        "binary packet",
    )
    k = "6431543"
    h, host, period = RUNS[k]
    (prior,) = [r for r in json.loads(raw) if r["kic"] == k and r["run"] == h]
    r = read(ROOT / "runs" / (h + ".json"))["result"]
    packet = read(S / (prior["packet"] + ".json"))
    require(packet["run"] == h, "packet")
    rows = [
        predict(item, r, period)
        for key, item in packet["inputs"].items()
        if key.startswith("tpf")
    ]
    require(
        [v["image"] for v in rows] == [v["image"] for v in prior["quarters"]], "stamps"
    )
    save(OUT / "leakage.json", rows)
    print(rows)
