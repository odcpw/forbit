"""Retained light curves or heavy-tailed noise, with blinded, exposure-integrated injections."""

from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.signal import lfilter
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "joint"))
import challenge as base
import store

HOSTS = {"training": 2048, "simulation": 4096, "archive": 640}
require = base.require


def draw(seed, i):
    token = base.key(seed, i, "physical-transfer-1")
    r = base.rng(token, i, "source")
    p = float(np.exp(r.uniform(np.log(3), np.log(42))))
    w = float(np.clip(r.uniform(0.073, 0.14) * p ** (1 / 3), 0.10, 0.36))
    kind = str(
        r.choice(
            ["target", "binary", "blend", "artifact", "activity", "null"],
            p=[0.42, 0.13, 0.12, 0.11, 0.12, 0.10],
        )
    )
    sn = math.exp(r.uniform(math.log(4), math.log(27)))
    mode = str(r.choice(["near", "harmonic", "absent"], p=[0.63, 0.22, 0.15]))
    bank = np.exp(r.uniform(np.log(2), np.log(55), 5))
    proposed = p * (1 + r.uniform(-0.72, 0.72) * w / 1400)
    if mode == "near":
        bank[:3] = [proposed, 0.5 * proposed, 2 * proposed]
        bank[3] = p * (1 + r.choice([-1, 1]) * r.uniform(1, 5) * w / 1400)
    if mode == "harmonic":
        bank[0] = proposed * r.choice([0.5, 2.0])
    r.shuffle(bank)
    truth = dict(kind=kind, width=w, period=p, mode=mode, faint=sn <= 8)
    source = dict(
        epoch=r.uniform(0, p),
        sn=sn,
        ingress=r.uniform(0.065, 0.44),
        ratio=r.uniform(0.17, 1),
        phase=r.uniform(0.29, 0.71),
        offset=r.uniform(0, 2 * np.pi),
        dilution=r.uniform(0.15, 1.1),
        sigma=math.exp(r.uniform(math.log(0.00032), math.log(0.0025))),
        movement=r.uniform(0.15, 1.35),
        centroid=r.random() > 0.43,
        jitter=r.choice([0, 1]) * r.uniform(0, 0.20) * w,
        modulation=r.uniform(100, 760),
        ttv=r.uniform(0, 2 * np.pi),
    )
    return base.key(token, i, "name").hex()[:32], bank.tolist(), truth, source, token


def simulate_background(r, band, a):
    dt = 1 / 48
    if band == "K":
        starts = 91 * np.arange(15) + r.uniform(4, 69, 15)
        spans = r.uniform(6, 10, 15)
        noise = a["sigma"]
    else:
        starts = [r.uniform(3350, 4900)]
        spans = [r.uniform(19, 27)]
        noise = a["sigma"] * np.exp(r.uniform(np.log(0.7), np.log(6.5)))
    pieces = []
    for j, (start, span) in enumerate(zip(starts, spans, strict=True)):
        x = np.arange(0, span, dt)
        n = len(x)
        rho = np.exp(-dt / r.uniform(0.04, 0.42))
        z = r.normal(size=n)
        z[1:] *= math.sqrt(1 - rho * rho)
        red = lfilter([1.0], [1.0, -rho], z)
        e = noise * r.uniform(0.75, 1.38) * r.uniform(0.84, 1.18, n)
        # Student innovations with unit variance and evolving correlated baselines.
        nu = r.uniform(3.5, 9.0)
        flux = e * (
            r.standard_t(nu, n) * math.sqrt((nu - 2) / nu)
            + r.uniform(0.11, 0.6) * red
            + r.normal()
        )
        flux += (
            noise
            * r.uniform(0, 0.95)
            * np.sin(2 * np.pi * x / r.uniform(1, 23) + r.uniform(0, 2 * np.pi))
        )
        keep = (r.random(n) > 0.075) & (
            abs(x - r.uniform(0.25, 0.75) * span) > r.uniform(0.1, 0.7)
        )
        pieces.append(np.array([x + start, flux, e, np.full(n, j)])[:, keep])
    t, y, e, g = np.hstack(pieces)
    t += 0.003 * np.sin(2 * np.pi * t / 365.25)
    dx, dy = r.normal(size=(2, len(t))) if a["centroid"] else (None, None)
    return band, t, y, e, g.astype(np.int32), dx, dy


def inject(raw, truth, a, depth, r):
    band, t, y, e, g, dx, dy = raw
    y = y.copy()
    p, w, kind = truth["period"], truth["width"], truth["kind"]
    shifted = t - a["jitter"] * np.sin(2 * np.pi * t / a["modulation"] + a["ttv"])
    dt = float(np.median(np.diff(t)))
    h = a["epoch"]
    if band == "T":
        depth *= a["dilution"]
        if kind == "blend":
            depth *= r.uniform(0.12, 3.3)
    dip = depth * base.eclipse(shifted, p, h, w, a["ingress"], dt)
    if kind in ("target", "binary", "blend") or (kind == "artifact" and band == "K"):
        y -= dip
    if kind == "blend" and dx is not None:
        shift = a["movement"] * dip / e
        dx = dx + shift * np.cos(a["offset"])
        dy = dy + shift * np.sin(a["offset"])
    if kind == "binary":
        y -= (
            depth
            * a["ratio"]
            * base.eclipse(shifted, p, h + p * a["phase"], 0.8 * w, 0.37, dt)
        )
    if kind == "activity":
        phase = 2 * np.pi * (t - h) / p + r.normal(0, 0.15)
        y -= depth * (0.54 * np.cos(phase) + 0.13 * np.cos(2 * phase + 0.45))
    return band, t, y, e, g, dx, dy


def realization(seed, i, background=None):
    name, bank, truth, a, key = draw(seed, i)
    if background is None:
        background = [
            simulate_background(base.rng(key, i, "noise" + b), b, a) for b in ("K", "T")
        ]
    k, t = background
    require(k[0] == "K" and t[0] == "T" and k[1][-1] < t[1][0], "invalid band order")
    sigma = max(np.median(k[3]), 1.4826 * np.median(abs(k[2] - np.median(k[2]))))
    depth = min(
        0.035, a["sn"] * sigma / math.sqrt(len(k[1]) * truth["width"] / truth["period"])
    )
    return name, bank, truth, a, key, k, t, depth


def observation(seed, i, background=None):
    name, bank, truth, a, key, k, t, depth = realization(seed, i, background)
    return (
        name,
        bank,
        [inject(b, truth, a, depth, base.rng(key, i, "extra" + b[0])) for b in (k, t)],
    )


def answer(seed, i, background=None):
    name, _, truth, a, key, _, t, depth = realization(seed, i, background)
    if truth["kind"] == "target":
        y = inject(t, truth, a, depth, base.rng(key, i, "extraT"))[2]
        truth["weak"] = bool(np.sum(((t[2] - y) / t[3]) ** 2) < 9)
    return name, truth


def roster(root):
    """Use metadata only. Never read pending, unrelated or freshly enrolled survey rows."""
    folder = root / "station"
    with store.snapshot(folder / "joint/measurements.sqlite") as db:
        rows = db.execute(
            "select kic,object_key,checksum from measurements order by object_key"
        ).fetchall()
    with store.snapshot(folder / "index.db") as db:
        sky = {str(k): (a, d) for k, a, d in db.execute("select kic,ra,dec from stars")}
    require(
        len(rows) == len({k for k, _, _ in rows}) == 942, "changed development sample"
    )
    a, d = np.radians([sky[str(k)] for k, _, _ in rows]).T
    tree = cKDTree(np.c_[np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])
    far = tree.query(tree.data, 2)[0][:, 1] > 2 * math.sin(math.radians(0.1) / 2)
    records = [
        (key, check) for (_, key, check), ok in zip(rows, far, strict=True) if ok
    ]
    require(len(records) >= HOSTS["archive"], "too few isolated fields")
    return records[: HOSTS["archive"]]


def manifest(rows):
    return sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()


def archived(root, expected):
    rows = roster(root)
    require(manifest(rows) == expected, "changed archive selection")
    with store.snapshot(root / "station/joint/measurements.sqlite") as db:
        for key, check in rows:
            text, raw, checksum = db.execute(
                "select metadata,data,checksum from measurements where object_key=?",
                (key,),
            ).fetchone()
            require(check == checksum, "changed measurement")
            (k, t), _ = store.decode(text, raw, checksum)
            # Divide into ~7-day blocks and keep whole blocks spread through the baseline.
            blocks = np.unique(np.floor((k[1] - k[1][0]) / 7))
            ids = blocks[
                np.linspace(0, len(blocks) - 1, min(22, len(blocks)), dtype=int)
            ]
            keep = np.isin(np.floor((k[1] - k[1][0]) / 7), ids)

            def part(curve, mask):
                return (
                    curve[0],
                    *(v[mask] if v is not None else None for v in curve[1:]),
                )

            yield part(k, keep), part(t, t[4] == t[4][0])


if __name__ == "__main__":
    print(manifest(roster(Path(sys.argv[1]))), "backgrounds")
