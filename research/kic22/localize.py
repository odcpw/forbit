"""Compare Kepler pixel-response likelihoods for KIC 4862377 and its neighbours."""

import argparse
import hashlib
import json
from functools import lru_cache
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, median_filter
from scipy.optimize import least_squares, minimize

HERE = Path(__file__).resolve().parent
INPUT = json.loads((HERE / "inputs.json").read_bytes())
TARGET = "2073477272689398144"
BRIGHT = "2073477277001654912"
EAST = "2073477272689399552"
FAINT = "2073477276995419008"
CAT = {row["source_id"]: row for row in INPUT["gaia"]}
CLOCK = INPUT["screen"]
D = CLOCK["hours"] / 24
P = CLOCK["period"]
E = CLOCK["epoch"]
ROOT = "https://archive.stsci.edu/missions/kepler/"


def fetch(folder, download):
    if download:
        folder.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name, key in INPUT["sha256"].items():
        path = folder / name
        if download and not path.exists():
            if name == "bonus.fits":
                url = INPUT["curve"]
            elif name.endswith(".gz"):
                url = ROOT + "target_pixel_files/0048/004862360/" + name
            else:
                url = ROOT + "fpc/prf/" + name
            with urlopen(url, timeout=120) as response:
                data = response.read(16 * 2**20)
            if hashlib.sha256(data).hexdigest() != key:
                raise ValueError("unexpected download " + name)
            with path.open("xb") as f:
                f.write(data)
        if hashlib.sha256(path.read_bytes()).hexdigest() != key:
            raise ValueError("wrong product " + name)
        paths[name] = path
    return paths


@lru_cache(maxsize=4)
def calibration(path):
    with fits.open(path, memmap=False) as hd:
        out = []
        for unit in hd[1:]:
            h = unit.header
            if h["CDELT1P"] != 0.02 or h["CDELT2P"] != 0.02:
                raise ValueError("PRF scale")
            values = unit.data.astype(float)
            out.append(([h["CRVAL1P"], h["CRVAL2P"]], values * (50**2 / values.sum())))
        return out


def coordinates(jyear):
    coords = {}
    for sid, r in CAT.items():

        def read(k, row=r):
            return float(row[k] or 0)

        dec = read("dec")
        scale = (jyear - 2016.0) / 3.6e6
        coords[sid] = np.array(
            [
                read("ra") + scale * read("pmra") / np.cos(np.deg2rad(dec)),
                dec + scale * read("pmdec"),
            ]
        )
    return coords


def fit_events(t, y, error, p=P, e=E, d=D):
    """Loss vectors with a fitted local slope and exposure-integrated box."""
    cycles = np.rint((t - e) / p).astype(int)
    dx = t - e - p * cycles
    exposure = 0.0204336
    h = np.clip((0.5 * (d + exposure) - abs(dx)) / exposure, 0, 1)
    levels = []
    floors = []
    ns = []
    for n in np.unique(cycles):
        j = (cycles == n) & (abs(dx) < 3 * d)
        x = dx[j] / d
        if (x < -0.85).sum() < 2 or (x > 0.85).sum() < 2 or (h[j] > 0.5).sum() < 2:
            continue
        design = np.column_stack([np.ones(len(x)), x, -h[j]])
        row = np.linalg.pinv(design)[2]
        levels.append(row @ y[j])
        floors.append(np.linalg.norm(row[:, None] * error[j], axis=0))
        ns.append(int(n))
    return np.array(levels), np.array(floors), np.array(ns)


def average(levels, floors):
    """Robust event average. Clip extreme observations independently per pixel."""
    med = np.median(levels, axis=0)
    scale = np.maximum(
        1.4826 * np.median(abs(levels - med), axis=0), np.median(floors, axis=0)
    )
    trimmed = np.clip(levels, med - 5 * scale, med + 5 * scale)
    mean = trimmed.mean(axis=0)
    sigma = np.maximum(
        np.std(trimmed, axis=0, ddof=1), np.median(floors, axis=0)
    ) / np.sqrt(len(levels))
    return mean, sigma


class Quarter:
    def __init__(self, path, paths):
        with fits.open(path, memmap=False) as hd:
            head = hd[0].header
            self.q = head["QUARTER"]
            ext = hd[1].header
            if (
                head["KEPLERID"] != 4862360
                or ext["BJDREFI"] != 2454833
                or abs(ext["TIMEDEL"] - 0.0204336) > 1e-6
            ):
                raise ValueError("unexpected time base or target")
            w = WCS(hd[2].header)
            data = hd[1].data
            ok = (data["QUALITY"] == 0) & np.isfinite(data["TIME"])
            y = data["FLUX"][ok].astype(float)
            error = data["FLUX_ERR"][ok].astype(float)
            pix = (np.isfinite(y + error) & (error > 0)).all(0)
            self.pixels = np.column_stack(np.nonzero(pix))[:, ::-1]
            self.y = y[:, pix]
            self.err = error[:, pix]
            self.t = data["TIME"][ok].astype(float)
            self.motion = np.array(
                [np.nanmedian(data[a][ok]) for a in ["POS_CORR1", "POS_CORR2"]]
            )
            anchors = np.array(
                [hd[2].header[k] for k in ("CRVAL1P", "CRVAL2P")]
            ) + self.pixels.mean(axis=0)
            self.channel = head["CHANNEL"]
            models = calibration(
                paths[f"kplr{head['MODULE']:02}.{head['OUTPUT']}_2011265_prf.fits"]
            )
            weight = np.array([1 / np.linalg.norm(anchors - xy) for xy, _ in models])
            self.prf = sum(
                r * v for r, (_, v) in zip(weight / weight.sum(), models, strict=True)
            )
        coords = coordinates(2000 + (np.median(self.t) + 2454833 - 2451545) / 365.25)
        self.xy = {
            k: np.array(w.world_to_pixel_values(*v)) + self.motion
            for k, v in coords.items()
        }
        east = 1 / 3600 / np.cos(np.deg2rad(coords[TARGET][1]))
        self.transform = np.column_stack(
            [
                np.array(w.world_to_pixel_values(*(coords[TARGET] + off)))
                + self.motion
                - self.xy[TARGET]
                for off in [[east, 0], [0, 1 / 3600]]
            ]
        )
        # Fit only the bright star and a sky pedestal in the median scene.
        scene = np.median(self.y, axis=0)

        def residual(z):
            return scene - z[2] * self.response(self.xy[BRIGHT] + z[:2]) - z[3]

        result = least_squares(
            residual,
            [0, 0, scene.sum(), 0],
            bounds=([-0.5, -0.5, 0, -np.inf], [0.5, 0.5, np.inf, np.inf]),
            loss="soft_l1",
            f_scale=50.0,
            x_scale="jac",
        )
        if not result.success:
            raise ValueError("registration failure")
        self.shift = result.x[:2]
        self.data = fit_events(self.t, self.y, self.err)
        self.n = len(self.data[0])
        self.loss, self.std = average(*self.data[:2])
        self.set_map(self.loss, self.std)

    def response(self, xy):
        u = (self.pixels - xy) * 50 + (np.array(self.prf.shape[::-1]) - 1) / 2
        return map_coordinates(self.prf, u.T[::-1], order=1, mode="constant", cval=0.0)

    def set_map(self, loss, std):
        self.inv = 1 / std
        self.im = self.project(loss)

    def project(self, arr):
        x = arr * self.inv
        return x - self.inv * (self.inv @ x) / (self.inv @ self.inv)

    def parts(self, k=TARGET, offset=(0, 0), register=True):
        xy = self.xy[k] + self.transform @ offset
        if register:
            xy = xy + self.shift
        f = self.response(xy)
        model = self.project(f)
        return np.array([self.im @ model, model @ model])


def stats(parts):
    num, info = np.sum(parts, axis=0)
    return dict(
        loss=round(float(num / info), 4),
        sigma=round(float(1 / np.sqrt(info)), 4),
        contrast=round(float(num / np.sqrt(info)), 3),
    )


def assess(frames, k=TARGET, offset=(0, 0), register=True):
    return stats([x.parts(k, offset, register) for x in frames])


def locate(frames, register=True):
    def z(offset):
        a, b = np.sum([x.parts(TARGET, offset, register) for x in frames], axis=0)
        return -a / np.sqrt(b)

    # Independent of the candidate source list. A global coarse scan followed
    # by a dense local mesh avoids optimising from a single corner pixel.
    x, y = min([(x, y) for x in range(-10, 11) for y in range(-10, 11)], key=z)
    start = min(
        [
            (x + i / 5, y + j / 5)
            for i in range(-8, 9)
            for j in range(-8, 9)
            if max(abs(x + i / 5), abs(y + j / 5)) <= 10
        ],
        key=z,
    )
    fit = minimize(z, start, method="Nelder-Mead", bounds=[(-10, 10)] * 2)
    if not fit.success:
        raise ValueError("position fit failed")
    return dict(
        offset=fit.x.round(3).tolist(),
        distance=round(float(np.linalg.norm(fit.x)), 3),
        contrast=round(float(-fit.fun), 3),
    )


def model_parts(q, sources):
    p = np.array([q.project(q.response(q.xy[k] + q.shift)) for k in sources])
    return p @ p.T, p @ q.im


def joint(frames, sources):
    matrices, rhs = zip(*(model_parts(q, sources) for q in frames), strict=True)
    info = sum(matrices)
    num = sum(rhs)
    fit = np.linalg.solve(info, num)
    sigma = np.sqrt(np.diag(np.linalg.inv(info)))
    return {
        k: dict(
            loss=round(float(f), 4),
            sigma=round(float(s), 4),
            contrast=round(float(f / s), 3),
        )
        for k, f, s in zip(sources, fit, sigma, strict=True)
    }


def photometry(q):
    # Invert the three spatial profiles and a sky term at each cadence.
    # A fixed offset in the extracted light has no effect on local depths.
    weight = 1 / np.median(q.err, axis=0)
    design = np.column_stack(
        [q.response(q.xy[k] + q.shift) for k in [TARGET, EAST, BRIGHT]]
        + [np.ones(len(weight))]
    )
    weights = np.linalg.pinv(weight[:, None] * design) * weight[None, :]
    f = q.y @ weights[1]
    # Suppress slow drifts without mixing quarters.
    f = f - median_filter(f, 41)
    scale = 1.4826 * np.median(abs(f - np.median(f)))
    return np.column_stack([q.t, f, np.full(len(f), scale)])


def fit_clock(t, f, w):
    # This is an observed, exposure-broadened width. No contact times inferred.
    pivot = E + 255 * P
    n = np.rint((t - pivot) / P)
    phase = t - pivot - P * n
    ok = abs(phase) < 0.22

    def loss(p):
        t0, dp, width, depth = p
        xx = (phase[ok] - t0 - n[ok] * dp * 1e-5) / width
        return (f[ok] + depth * np.exp(-0.5 * xx**2)) / w[ok]

    fit = least_squares(
        loss,
        [0, 0, 0.025, 60],
        loss="soft_l1",
        x_scale="jac",
        bounds=([-0.05, -10, 0.005, 0], [0.05, 10, 0.10, 500]),
    )
    if not fit.success:
        raise ValueError("clock fit failed")
    t0, dp, width, depth = fit.x
    se = np.sqrt(np.diag(np.linalg.inv(fit.jac.T @ fit.jac)))
    return dict(
        epoch=round(pivot + t0, 8),
        period=round(P + dp * 1e-5, 10),
        formal_period_error_s=round(se[1] * 0.864, 4),
        width_hours=round(24 * width, 4),
        amplitude=round(depth, 3),
    )


def event_check(curves, p, e):
    blocks = []
    for c in curves:
        t, f, w = c.T
        vals, _, ns = fit_events(t, f[:, None], w[:, None], p, e)
        blocks.append(np.column_stack([ns, vals]))
    return np.vstack(blocks)


def robust_events(rows):
    y = rows[:, 1]
    med = np.median(y)
    width = 5 * 1.4826 * np.median(abs(y - med))
    x = np.clip(y, med - width, med + width)
    return dict(
        n=len(x),
        depth=round(x.mean(), 4),
        standard_error=round(x.std(ddof=1) / np.sqrt(len(x)), 4),
    )


def aperture_audit(path):
    with fits.open(path, memmap=False) as hd:
        head = hd[0].header
        if (
            head["KEPLERID"] != 4862377
            or head["TPFORG"] != 4862360
            or head["GAIAID"] != "Gaia DR3 " + TARGET
        ):
            raise ValueError("wrong light curve")
        d = hd[1].data
        a, b = d["FLUX"], d["SAP_FLUX"]
        ok = (d["SAP_QUALITY"] == 0) & np.isfinite(a + b) & (b > 0)
        ratio = a[ok] / b[ok]
        return dict(
            quarters=np.unique(d["QUARTER"][ok]).tolist(),
            samples=len(ratio),
            flux_over_sap=float(np.median(ratio)),
            ratio_scatter=float(np.std(ratio)),
        )


def study(paths):
    frames = [
        Quarter(path, paths) for name, path in paths.items() if name.endswith(".gz")
    ]
    if [q.q for q in frames] != list(range(1, 18)):
        raise ValueError("incomplete field")
    coords = coordinates(2011)
    angles = {
        k: (v - coords[TARGET]) * [3600 * np.cos(np.deg2rad(coords[TARGET][1])), 3600]
        for k, v in coords.items()
    }
    alternatives = {
        k: dict(
            east_north=a.round(3).tolist(),
            distance=round(float(np.linalg.norm(a)), 3),
            **assess(frames, k),
        )
        for k, a in angles.items()
        if np.linalg.norm(a) <= 18
    }
    sources = (TARGET, EAST, BRIGHT)
    partitions = {"initial": frames[1:5], "other": frames[:1] + frames[5:]}
    for ch in sorted({f.channel for f in frames}):
        partitions["channel_" + str(ch)] = [f for f in frames if f.channel == ch]
    apertures = [photometry(f) for f in frames]
    clock = fit_clock(*np.vstack(apertures).T)
    a = event_check(apertures, P, E)
    b = event_check(apertures, P, E + P / 2)
    ephemerides = dict(
        all=clock,
        first=fit_clock(*np.vstack(apertures[:11]).T),
        last=fit_clock(*np.vstack(apertures[11:]).T),
    )
    raw = locate(frames, False)
    peak = locate(frames)
    # Restore the primary maps after estimating the secondary.
    for f in frames:
        f.set_map(*average(*fit_events(f.t, f.y, f.err, e=E + P / 2)[:2]))
    secondary = dict(
        all=joint(frames, sources),
        first=joint(frames[:11], sources),
        last=joint(frames[11:], sources),
        peak=locate(frames),
    )
    for f in frames:
        f.set_map(f.loss, f.std)
    return dict(
        half_cycle_spatial=secondary,
        quarter=[
            dict(
                quarter=q.q,
                events=q.n,
                channel=q.channel,
                target_xy=q.xy[TARGET].round(3).tolist(),
                east_xy=q.xy[EAST].round(3).tolist(),
                east_response=round(float(q.response(q.xy[EAST] + q.shift).sum()), 4),
                shift=q.shift.round(3).tolist(),
                joint=joint([q], sources),
            )
            for q in frames
        ],
        stars=alternatives,
        unconstrained=peak,
        max_distance_from_east_arcsec=round(
            max(float(np.linalg.norm(angles[EAST] - v["offset"])) for v in [peak, raw]),
            3,
        ),
        no_registration=raw,
        simultaneous=joint(frames, sources),
        extra_neighbour=joint(frames, (*sources, FAINT)),
        groups={
            k: dict(joint=joint(fs, sources), peak=locate(fs))
            for k, fs in partitions.items()
        },
        excluding_channel={
            str(ch): locate([f for f in frames if f.channel != ch])
            for ch in sorted({q.channel for q in frames})
        },
        light_curve=aperture_audit(paths["bonus.fits"]),
        epochs=ephemerides,
        timing=dict(
            primary=robust_events(a),
            even=robust_events(a[a[:, 0] % 2 == 0]),
            odd=robust_events(a[a[:, 0] % 2 == 1]),
            half_cycle=robust_events(b),
        ),
        promoted=False,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    print(
        json.dumps(
            study(fetch(args.folder, args.download)),
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
