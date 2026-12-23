"""Independent post-seal pixel calculation. Uses stored geometry and frequencies, no labels."""

import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile

from astropy.io import fits
import numpy as np
from scipy.linalg import lstsq
from scipy.special import erf

HERE = Path(__file__).resolve().parent


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def spatial_basis():
    # Coordinates relative to the lower left corner, centres at 0..8.
    y, x = np.mgrid[:9, :9].reshape(2, -1)
    background = np.stack([x**i * y**j for i in range(3) for j in range(3 - i)], axis=1)
    return background @ np.linalg.pinv(background)


SKY = spatial_basis()


def profiles(xy):
    templates = []
    for width in [0.60, 0.78, 1.0]:
        for center in xy:
            axes = np.diff(
                erf((np.arange(10)[:, None] - 0.5 - center) / (2**0.5 * width)), axis=0
            )
            templates.append(np.outer(axes[:, 1], axes[:, 0]).ravel())
    shapes = np.array(templates).T
    shapes -= SKY @ shapes
    return shapes / np.linalg.norm(shapes, axis=0)


def measure(folder, field, meta, frequencies):
    archive = folder / f"{field}-{meta['sector']:02}.zip"
    payload = archive.read_bytes()
    check(digest(payload) == meta["archive"], "input changed")
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        [raw] = [z.read(name) for name in z.namelist() if name.endswith(".fits")]
    check(digest(raw) == meta["product"], "product mismatch")
    with fits.open(io.BytesIO(raw)) as f:
        data = f[1].data
        mask = (data["QUALITY"] == 0) & np.isfinite(data["TIME"])
        t = data["TIME"][mask].astype("<f8")
        check(
            digest(np.where(mask)[0].astype("<i4").tobytes()) == meta["rows"], "indices"
        )
        check(digest(t.tobytes()) == meta["times"], "timestamps")
        pixels = np.asarray(data["FLUX"][mask], dtype=float).reshape(len(t), 81)
    if not np.all(np.isfinite(pixels)):
        raise ValueError("nonfinite pixel in scored field")
    # Fit all 81 time series first, using QR with column pivoting. Then
    # project the harmonic coefficient maps onto the two spatial profiles.
    time = t - 1500.0
    breaks = t < (t[0] + t[-1]) / 2
    cubics = np.zeros((len(t), 8))
    for i, group in enumerate([breaks, ~breaks]):
        cubics[group, 4 * i : 4 * i + 4] = np.vander(t[group] - t[group].mean(), 4)
    shapes = profiles(meta["positions"])
    projected = []
    for i, freq in enumerate(frequencies):
        wave = np.exp(2j * np.pi * (time[:, None] * freq) * np.arange(1, 5))
        design = np.column_stack([cubics, wave.real, wave.imag])
        coeff, _, rank, _ = lstsq(design, pixels, lapack_driver="gelsy")
        check(rank == 16, "rank")
        if not i:
            # The two display layers use the same time fit. Remove smooth sky
            # from each coefficient before computing the second amplitude map.
            raw = coeff[8:]
            image = np.stack(
                [
                    np.linalg.norm(layer, axis=0).reshape(9, 9)
                    for layer in (raw, raw - raw @ SKY)
                ]
            )
        projected.append((coeff[8:] @ shapes).T.reshape(3, 2, 8))
    return np.array(projected), image


def audit(folder):
    expected = (HERE / "predictions.sha256").read_text().strip()
    sealed = (HERE / "predictions.json").read_bytes()
    check(digest(sealed) == expected, "unsealed predictions")
    rows = json.loads(sealed)
    manifest = (HERE / "coverage.json").read_bytes()
    check(digest(manifest) == rows["coverage"], "coverage")
    observations = json.loads(manifest)["rows"]
    images = {}
    for obs, p in zip(observations, rows["rows"], strict=True):
        name = obs["field"]
        check(p["field"] == name, "order")
        if p["status"] != "scored":
            check(
                "rotation" not in obs
                or p["status"] in ("invalid locked flux", "singular temporal basis"),
                "omission",
            )
            continue
        (a, im1), (b, im2) = [
            measure(folder, name, v, p["frequencies"]) for v in obs["visits"]
        ]
        first = np.linalg.norm(a, axis=-1) ** 2
        last = np.linalg.norm(b, axis=-1) ** 2
        joint = (first + last) / 2 - np.linalg.norm(a - b, axis=-1) ** 2
        fence = np.clip(joint[2:].max(axis=(0, 2)), 0, None)
        for j, which in enumerate(["real", "placebo"]):
            result = p[which]
            for key, calc in (
                ("first_power", first[j]),
                ("second_power", last[j]),
                ("gain", joint[j]),
                ("threshold", fence),
            ):
                np.testing.assert_allclose(
                    calc,
                    result[key],
                    rtol=1e-6,
                    atol=1e-8,
                    err_msg=f"{name} {which} {key}",
                )
            delta = np.stack(
                [np.diff(arr[j], axis=1)[:, 0] for arr in [first, last, joint]]
            )
            for gap, label in zip(delta[:, 1], ["early", "late", "joint"], strict=True):
                check((None if gap == 0 else int(gap > 0)) == result[label], "choice")
            vote = None
            for star, sign in enumerate([-1, 1]):
                if (
                    np.all(sign * delta > 0)
                    and np.all(joint[j, :, star] > fence)
                    and 30 <= obs["rotation"] <= 150
                ):
                    vote = star
            check(vote == result["guarded"], "guarded decision")
        images[name] = [im1.tolist(), im2.tolist()]
    return images


if __name__ == "__main__":
    maps = audit(Path(sys.argv[1]))
    print("Independent pixel fits agree on", len(maps), "scored fields.")
    if len(sys.argv) == 3:
        with Path(sys.argv[2]).open("x") as f:
            json.dump(maps, f, allow_nan=False)
