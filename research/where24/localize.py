"""Two visits, two candidate positions, one fixed frequency. Does an eclipse move with the star?"""

import io
from pathlib import Path
import sys

import numpy as np
from scipy.special import ndtr
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from capture import (
    N,
    coordinates,
    coverage,
    encode,
    fields,
    path,
    read,
    require,
    save,
    sha,
    unpack,
)

WIDTHS = (0.60, 0.78, 1.00)
ORDERS = np.arange(1, 5)
Y, X = np.indices((N, N), dtype=float).reshape(2, -1) - (N - 1) / 2
SKY = np.linalg.qr(np.column_stack([np.ones(N * N), X, Y, X * X, X * Y, Y * Y]))[0]


def response(xy, width):
    # Integrate a normalized Gaussian over each unit pixel. Project away
    # the same sky modes as in the image and scale to unit squared norm.
    x, y = xy - (N - 1) / 2

    def part(z):
        return ndtr((z + 0.5) / width) - ndtr((z - 0.5) / width)

    p = part(X - x) * part(Y - y)
    p -= SKY @ (SKY.T @ p)
    return p / np.linalg.norm(p)


def clocks(r):
    # Gaia DR3 rates per TCB day, converted to TDB days.
    primary = r["frequency"] / (1 - 1.550519768e-8)
    rng = np.random.Generator(np.random.PCG64(int(r["field"], 16)))
    decoys = []
    for val in rng.uniform(0.22, 2.8, 10000):
        if np.min(abs(ORDERS[:, None] * primary - ORDERS[None, :] * val)) < 0.08:
            continue
        if all(abs(x - val) > 0.055 for x in decoys):
            decoys.append(float(val))
            if len(decoys) == 16:
                return [primary] + decoys
    raise ValueError("negative clock geometry")


def amplitudes(t, cube, xy, frequencies):
    require(
        cube.shape == (len(t), N, N) and np.isfinite(cube).all(), "invalid locked flux"
    )
    response_set = np.array([[response(pos, w) for pos in xy] for w in WIDTHS])
    rates = cube.reshape(len(t), -1) @ response_set.reshape(-1, N * N).T
    # The harmonics are fitted simultaneously with a separate cubic
    # background on either side of the downlink interval.
    u = (t - (t.min() + t.max()) / 2) / np.ptp(t)
    nuisance = np.column_stack(
        [(u**j) * (mask) for mask in (u < 0, u >= 0) for j in range(4)]
    )
    out = []
    for nu in frequencies:
        phase = 2 * np.pi * (t[:, None] - 1500) * nu * ORDERS
        design = np.column_stack([np.cos(phase), np.sin(phase), nuisance])
        coeff, _, rank, _ = np.linalg.lstsq(design, rates, rcond=1e-10)
        require(rank == design.shape[1], "singular temporal basis")
        out.append(coeff[:8].T.reshape(len(WIDTHS), 2, 8))
    return np.array(out)


def winner(power):
    return None if power[0] == power[1] else int(power[1] > power[0])


def predict(a, b, angle, which):
    # Per-star predictive gain relative to a zero harmonic vector, averaged
    # over the two train/test directions. The unweighted detector units are
    # the same in both primary-mission sectors.
    first = (a * a).sum(-1)
    second = (b * b).sum(-1)
    gain = 2 * (a * b).sum(-1) - 0.5 * (first + second)
    candidate = winner(gain[which, 1])
    singles = [winner(power[which, 1]) for power in (first, second)]
    all_agree = candidate is not None and all(
        winner(scores) == candidate
        for bank in (first, second, gain)
        for scores in bank[which]
    )
    # Index one is a held-out unrelated frequency. The other 15 define
    # the same hurdle for that placebo and the real clock.
    threshold = np.maximum(0, gain[2:].max(axis=(0, 2)))
    beats = bool(
        candidate is not None and np.all(gain[which, :, candidate] > threshold)
    )
    accept = all_agree and beats and 30 <= angle <= 150
    return dict(
        early=singles[0],
        late=singles[1],
        joint=candidate,
        guarded=candidate if accept else None,
        consistent=all_agree,
        beats_controls=beats,
        gain=gain[which].tolist(),
        threshold=threshold.tolist(),
        first_power=first[which].tolist(),
        second_power=second[which].tolist(),
    )


def visit(folder, r, v, frequencies):
    s = v["sector"]
    payload = path(folder, r, s).read_bytes()
    require(sha(payload) == v["archive"], "file changed")
    with fits.open(io.BytesIO(unpack(payload)), memmap=False) as f:
        geo, t, idx = coordinates(f, r, s)
        require(all(v[k] == x for k, x in geo.items()), "geometry changed")
        cube = f[1].data["FLUX"][idx].astype(float)
        return amplitudes(t, cube, np.asarray(geo["positions"]), frequencies)


def apply(folder, check):
    sealed = read(HERE / "coverage.json")
    require(coverage(folder) == sealed, "timing changed")
    mark = sha(encode(sealed))
    if not check:
        save(folder / "opened.json", dict(coverage=mark))
    rows = []
    for r, c in zip(fields(), sealed["rows"], strict=True):
        require(r["field"] == c["field"], "different field order")
        item = dict(field=r["field"])
        if "rotation" not in c:
            item["status"] = "no two visits"
        else:
            freqs = clocks(r)
            try:
                a, b = (visit(folder, r, v, freqs) for v in c["visits"])
            except ValueError as exc:
                if str(exc) not in ("invalid locked flux", "singular temporal basis"):
                    raise
                item["status"] = str(exc)
            else:
                item.update(
                    status="scored",
                    real=predict(a, b, c["rotation"], 0),
                    placebo=predict(a, b, c["rotation"], 1),
                    frequencies=freqs,
                )
        rows.append(item)
    result = dict(rows=rows, coverage=mark)
    if check:
        require(
            encode(result) == (HERE / "predictions.json").read_bytes(),
            "raw replay differs",
        )
    else:
        save(folder / "predictions.json", result)
    print(sha(encode(result)), len(rows), "fields")


if __name__ == "__main__":
    require(
        len(sys.argv) == 3 and sys.argv[1] in ("predict", "replay"),
        "predict|replay DIR",
    )
    apply(Path(sys.argv[2]), sys.argv[1] == "replay")
