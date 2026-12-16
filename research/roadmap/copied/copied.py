"""Offline Kepler detector-column diagnostic for the spent family in experiment 04."""

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
HELD = (4, 8, 12, 16)
CONTROLS = (0.18, 0.25, 0.32, 0.39, 0.46)
MODELS = ("zero", "flat", "column", "minus_two", "plus_two")
EVENTS = ("primary", "secondary")
QUARTERS = range(1, 18)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def write(path, item):
    with path.open("x") as out:
        json.dump(item, out, indent=2, allow_nan=False)
        out.write("\n")


def make(root, folder):
    """Build the private replay from a pinned manifest and raw MAST products."""
    lab = HERE.parents[1] / "clocklab" / "contamination"
    sys.path.insert(0, str(lab))
    from eclipses import Stamp
    from inputs import roster

    folder.mkdir(mode=0o700)
    manifest = read(root / "manifest.json")
    targets = manifest["targets"]
    require(len(set(targets)) == len(targets) == 4, "one donor and three recipients")
    donor, *others = targets
    ephemeris = next(r for r in roster() if r["kic"] == donor)
    require(
        manifest["period"] == ephemeris["period"]
        and abs(manifest["epoch"] - (ephemeris["btjd"] + 2167)) < 1e-8,
        "clock differs from the original spent catalogue",
    )
    name = "dr25.Results-Final.txt"
    checksums = read(lab / "checksums.json")
    require(sha(root / name) == checksums[name], "wrong DR25 register")
    links = set()
    for line in (root / name).read_text().splitlines():
        if line and not line.startswith("#"):
            values = line.split()
            links.add((int(values[1]), int(values[3])))
    register = {
        "donor_recipients": sum(d == donor for _, d in links),
        "direct_links": sum((r, donor) in links for r in others),
        "any_listed_as_recipient": sum(any(a == r for a, _ in links) for r in others),
        "manifest": sha(root / "manifest.json"),
    }
    write(folder / "register.json", register)
    codes = sorted({n[14:27] for n in checksums if n.startswith("kplr")})
    require(len(manifest["files"]) == 68, "incomplete archive")
    for q, code in zip(QUARTERS, codes, strict=True):
        stars = []
        for k in targets:
            name = f"kplr{k:09d}-{code}_lpd-targ.fits.gz"
            f = root / name
            require(sha(f) == manifest["files"][name], "changed MAST product")
            stars.append(Stamp(f, k, q))
        d = stars[0]
        common = d.cad[d.good]
        for v in stars[1:]:
            require(v.channel == d.channel, "different output")
            common = np.intersect1d(common, v.cad[v.good])
        require(len(common) > 400, "too few common samples")
        data = {"channel": d.channel}
        for j, v in enumerate(stars):
            idx = np.searchsorted(v.cad, common)
            require(np.array_equal(v.cad[idx], common), "cadence mismatch")
            if j == 0:
                t, sc = d.t[idx], d.spacecraft[idx]
                data["phase"] = (t - manifest["epoch"]) / manifest["period"]
            else:
                dt = np.abs(sc - v.spacecraft[idx]) * 86400
                require(dt.max() < 1, "exposures do not coincide")
                data[f"clock{j}"] = [dt.max(), np.abs(t - v.t[idx]).max() * 86400]
                data[f"offset{j}"] = v.centre - d.centre
                data[f"raw{j}"] = v.raw[idx]
            data[f"flux{j}"] = v.flux[idx].astype(np.float32)
            data[f"ap{j}"] = v.aperture
            data[f"x{j}"] = v.xy[:, 0] - round(d.centre[0])
        np.savez_compressed(folder / f"{q}.npz", **data)


def fingerprint(phase, sap, centre):
    """Quarter-specific, exposure-integrated donor waveform. No recipient intensities."""
    delta = (phase - centre + 0.5) % 1 - 0.5
    base = np.median(sap[(abs(delta) >= 0.07) & (abs(delta) < 0.10)])
    bins = np.floor(delta * 250).astype(int)
    occupied = np.unique(bins[abs(delta) < 0.1])
    knots = (occupied + 0.5) / 250
    loss = np.array([base - np.median(sap[bins == k]) for k in occupied])
    loss[abs(knots) > 0.06] = 0
    require(loss.max() > 0 and len(knots) > 20, "donor fingerprint unavailable")
    return knots, loss / loss.max()


def contrast(phase, centre, profile):
    """Fit depth using one linear continuum per supported local window."""
    cycle = np.rint(phase - centre)
    dt = phase - centre - cycle
    pulse = np.interp(dt, *profile, left=0, right=0)
    residual = np.zeros(len(phase))
    used = 0
    for k in np.unique(cycle):
        i = (cycle == k) & (abs(dt) < 0.10)
        u = dt[i]
        if min(sum(u < -0.065), sum(u > 0.065)) < 2 or sum(abs(u) < 0.04) < 4:
            continue
        design = np.column_stack((np.ones(len(u)), u))
        residual[i] = (
            pulse[i] - design @ np.linalg.lstsq(design, pulse[i], rcond=None)[0]
        )
        used += 1
    require(used >= 5 and residual @ pulse > 0, "insufficient phase coverage")
    return -residual / (residual @ pulse), pulse


def measure(doc, q):
    phase = doc["phase"]
    donor = doc["flux0"].astype(float)
    sap = donor[:, doc["ap0"]].sum(1)
    filters = []
    quiet = []
    for centre in (0, 0.65):
        profile = fingerprint(phase, sap, centre)
        w, pulse = zip(*(contrast(phase, c, profile) for c in (centre, *CONTROLS)))
        filters.append(w)
        quiet.append(pulse[1:])
    weights = np.array(filters)
    source = weights[:, 0] @ sap
    require(np.all(source > 0), "invalid source depth")
    primary = weights[0, 0] @ donor
    cols = doc["x0"]
    response = {
        x: max(0, primary[cols == x].sum()) / source[0] for x in np.unique(cols)
    }
    for j in range(1, 4):
        x, ap = doc[f"x{j}"], doc[f"ap{j}"]
        y = doc[f"flux{j}"].astype(float)
        scale = np.median(y[:, ap].sum(1))
        require(scale > 0, "invalid aperture reference")
        shape = np.array(
            [
                np.zeros(len(x)),
                np.ones(len(x)),
                *[[response.get(c - dx, 0) for c in x] for dx in (0, -2, 2)],
            ]
        )
        projected = shape[2, ap].sum()
        require(projected > 0, "donor columns missing from aperture")
        # Add one shifted fingerprint at a time to the calibrated *pixels*.
        # Each quiet-window contrast is recomputed on the changed scene.
        planted = np.empty((2, len(CONTROLS), len(CONTROLS)))
        for h in range(2):
            amp = 1e-4 * scale * source[h] / source[0]
            for k, pulse in enumerate(quiet[h]):
                pixels = y - np.outer(pulse, amp * shape[2] / projected)
                planted[h, k] = (weights[h, 1:] @ pixels)[:, ap].sum(1) * 1e6 / scale
            unplanted = (weights[h, 1:] @ y)[:, ap].sum(1) * 1e6 / scale
            require(
                np.allclose(
                    planted[h].diagonal() - unplanted,
                    100 * source[h] / source[0],
                    atol=1e-5,
                    rtol=0,
                ),
                "wrong planted depth",
            )
        for product, pix in (("calibrated", y), ("raw", doc[f"raw{j}"])):
            images = weights @ pix
            yield {
                "pair": j,
                "q": q,
                "product": product,
                "ap": ap,
                "scale": scale,
                "shape": shape,
                "measured": images[:, 0],
                "depth": images[:, :, ap].sum(2) * 1e6 / scale,
                "source": source,
                "planted": planted,
            }


def fit(rows):
    # A signed scalar for each model, recipient and product. Use only primary data.
    num = np.zeros(len(MODELS))
    den = np.zeros(len(MODELS))
    for r in rows:
        require(r["q"] not in HELD, "orientation leakage")
        x = r["shape"] * r["source"][0]
        num += x @ r["measured"][0]
        den += np.sum(x * x, axis=1)
    require(np.all(den[1:] > 0), "unobservable model")
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0)


def first(values):
    return (values[:, 0] > 0) & (values[:, 0] > values[:, 1:].max(axis=1))


def recovered(r):
    planted = r["planted"]
    hits = np.zeros(2, int)
    for i in range(len(CONTROLS)):
        hits += first(np.roll(planted[:, i], -i, axis=1))
    return hits


def summarize(rows, gain, calibrated):
    aperture, image, predicted = [], [], []
    for r in rows:
        model = (gain[:, None] * r["shape"])[:, None, :] * r["source"][None, :, None]
        pred = model[:, :, r["ap"]].sum(-1) * 1e6 / r["scale"]
        predicted.append(pred)
        aperture.append(np.abs(pred - r["depth"][:, 0]))
        image.append(np.abs(model - r["measured"]).mean(-1) * 1e6 / r["scale"])
    summary = {
        "first": np.sum([first(r["depth"]) for r in rows], axis=0).tolist(),
        "depth": np.array([r["depth"][:, 0] for r in rows]).round(4).tolist(),
        "quiet": np.array([r["depth"][:, 1:] for r in rows]).round(4).tolist(),
        "column_predictions": np.array(predicted)[:, 2].round(4).tolist(),
        "mae": {
            name: {
                "aperture": np.mean(aperture, axis=0)[m].round(4).tolist(),
                "pixel": np.mean(image, axis=0)[m].round(4).tolist(),
            }
            for m, name in enumerate(MODELS)
        },
    }
    if calibrated:
        summary["planted_first"] = sum(recovered(r) for r in rows).tolist()
    return summary


def analyze(folder):
    products = ("calibrated", "raw")
    roster = {(j, p): [] for j in range(1, 4) for p in products}
    receipt = hashlib.sha256()
    register = folder / "register.json"
    receipt.update(register.read_bytes())
    offsets, clocks, channels = [], [], []
    samples = 0
    # Fit gains before opening the omitted recipient images.
    for held in (False, True):
        if held:
            gains = {key: fit(rows) for key, rows in roster.items()}
        for q in QUARTERS:
            if (q in HELD) != held:
                continue
            path = folder / f"{q}.npz"
            receipt.update(bytes.fromhex(sha(path)))
            with np.load(path, allow_pickle=False) as doc:
                channels.append(int(doc["channel"]))
                samples += len(doc["phase"])
                offsets.extend(doc[f"offset{j}"] for j in range(1, 4))
                clocks.extend(doc[f"clock{j}"] for j in range(1, 4))
                for row in measure(doc, q):
                    roster[row["pair"], row["product"]].append(row)
    require(
        len(set(channels[-4:])) == 1 and channels[-1] not in channels[:-4],
        "roll overlap",
    )
    result = {
        "method": sha(Path(__file__)),
        "design": sha(HERE / "design.md"),
        "packet": receipt.hexdigest(),
        "register": read(register),
        "training_quarters": [q for q in QUARTERS if q not in HELD],
        "omitted_quarters": list(HELD),
        "events": list(EVENTS),
        "controls": list(CONTROLS),
        "exposures": samples,
        "outputs": len(set(channels)),
        "clock_max_seconds": np.max(clocks, axis=0).round(6).tolist(),
        "max_abs_column_distance": round(
            float(np.max(np.abs(np.array(offsets)[:, 0]))), 3
        ),
        "negative_row_offsets": int((np.array(offsets)[:, 1] < 0).sum()),
    }
    for p in products:
        result[p] = {}
        for j, label in enumerate("ABC", 1):
            rows = roster[j, p]
            gain = gains[j, p]
            result[p][label] = {
                "gain_ppm": (gain * 1e6).round(6).tolist(),
                "training_first": np.sum(
                    [first(r["depth"]) for r in rows if r["q"] not in HELD], axis=0
                ).tolist(),
                "omitted": summarize(
                    [r for r in rows if r["q"] in HELD], gain, p == "calibrated"
                ),
            }
    return result


def check(left, right):
    if isinstance(left, dict):
        require(left.keys() == right.keys(), "different fields")
        for key in left:
            check(left[key], right[key])
    elif isinstance(left, list):
        for x, y in zip(left, right, strict=True):
            check(x, y)
    elif isinstance(left, float):
        require(np.isclose(left, right, atol=1.1e-4, rtol=0), "different measurement")
    else:
        require(left == right, "different receipt or decision")


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    parser.add_argument("--from-archive", type=Path)
    parser.add_argument(
        "--record", type=Path, help="write an independent result to a new path"
    )
    args = parser.parse_args()
    if args.from_archive:
        make(args.from_archive, args.packet)
    result = analyze(args.packet)
    if args.record:
        write(args.record, result)
    else:
        check(read(HERE / "result.json"), result)
        print(
            "Verified one development family, three recipients and 17 quarters.",
            result["exposures"],
            "shared exposures.",
        )
