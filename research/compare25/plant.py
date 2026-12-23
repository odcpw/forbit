"""Prepare anonymized challenges. This is the only stage with both answers and original pixels."""

import io
import os
import json
from pathlib import Path
import sys
import secrets
import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from batch import roster, geometry, file, coverage
from capture import sha, unpack, read, require, encode, save

ROLES = ("target", "empty", "third", "other_rate")
DEPTHS = [500, 1500, 5000, 15000]
SPLITS = ("cal", "test")


def draw(rows):
    rng = np.random.default_rng(secrets.randbits(128))
    design = {}
    for cam in range(1, 5):
        for ccd in range(1, 5):
            block = [r for r in rows if r["camera"] == cam and r["ccd"] == ccd]
            depths = rng.permutation(DEPTHS * (len(block) // 4))
            sides = rng.permutation([False, True] * (len(block) // 2))
            for r, depth, faint in zip(block, depths, sides, strict=True):
                rate = rng.uniform(0.3, 1.25)
                orders = np.arange(1, 5)
                for alt in rng.uniform(0.3, 1.25, 1000):
                    if np.abs(rate * orders[:, None] - alt * orders).min() > 0.08:
                        break
                else:
                    raise ValueError("no control")
                dim = int(r["coords"][1]["tmag"] > r["coords"][0]["tmag"])
                design[r["field"]] = dict(
                    ids={name: secrets.token_hex(10) for name in ROLES},
                    host=dim if faint else 1 - dim,
                    ppm=int(depth),
                    rate=rate,
                    alt=alt,
                    phase=rng.random(),
                    duty=rng.uniform(0.045, 0.095),
                    offset=rng.normal(0, 0.045, 2).tolist(),
                    distance=rng.uniform(1.15, 1.95) * rng.choice([-1, 1]),
                )
    return design


def keys(root):
    masses = {}
    for split in SPLITS:
        k = draw([r for r in roster() if r["split"] == split])
        save(root / f"{split}-key.json", k)
        masses[split] = sha(encode(k))
    save(HERE / "commitments.json", masses)


def library(root):
    known = {}
    for line in (HERE / "prf.sha256").read_text().splitlines():
        digest, rel = line.split()
        p = root / "prf" / rel
        require(sha(p.read_bytes()) == digest, "PRF drift")
        known.setdefault(p.parent.name, []).append(
            (int(p.name[-9:-5]), int(p.name[-17:-13]), p)
        )
    require(
        len(known) == 16 and all(len(group) == 25 for group in known.values()), "grid"
    )
    return known


def kernel(grid, v, point):
    # Use one empirical detector node and one discrete subpixel sample. No
    # Gaussian fit or TESS_Localize interpolation enters the injection.
    x, y = point
    col = v["detector"]["columns"][0] + x
    row = v["detector"]["rows"][0] + y
    _, _, p = min(grid, key=lambda g: (g[0] - col) ** 2 + (g[1] - row) ** 2)
    xc, yc = np.floor(point + 0.5).astype(int)
    dx, dy = np.rint(9 * (point - [xc, yc])).astype(int)
    profile = fits.getdata(p, 0, memmap=False)[4 - dy :: 9, 4 - dx :: 9].astype(float)
    profile = np.maximum(profile, 0)
    profile /= profile.sum()
    # A source centred on pixel 1 or 7 only covers eight stamp pixels
    # along that axis. Extend the finite model by zero, without wrapping.
    require(0 <= xc < 9 and 0 <= yc < 9, "source outside stamp")
    patch = np.pad(profile, 2)[8 - yc : 17 - yc, 8 - xc : 17 - xc]
    require(patch.shape == (9, 9) and np.isfinite(patch).all(), "injection footprint")
    return patch


def signal(k, t, rate):
    samples = t[:, None] + ((np.arange(15) + 0.5) / 15 - 0.5) / 48
    z = np.abs(((samples - 1500) * rate + k["phase"] + 0.5) % 1 - 0.5) * 2 / k["duty"]
    return np.clip((1 - z) / 0.2, 0, 1).mean(1)


def make(r, v, k, root, grid, dest):
    if v["state"] != "ready":
        return "coverage"
    payload = file(root, r).read_bytes()
    require(sha(payload) == v["archive"], "changed archive")
    with fits.open(io.BytesIO(unpack(payload)), memmap=False) as f:
        geo, t, idx = geometry(f, r)
        require(all(v[key] == val for key, val in geo.items()), "changed geometry")
        pixels = f[1].data["FLUX"][idx].astype(float)
        error = f[1].data["FLUX_ERR"][idx].astype("f4")
    if not (
        np.isfinite(pixels).all() and np.isfinite(error).all() and np.all(error > 0)
    ):
        return "invalid inputs"
    xy = np.array(v["positions"])
    dx, dy = xy[1] - xy[0]
    third = xy.mean(0) + np.array([-dy, dx]) * k["distance"] / np.hypot(dx, dy)
    amplitude = 10 ** ((20.44 - r["coords"][k["host"]]["tmag"]) / 2.5) * k["ppm"] * 1e-6
    header = [
        r["sector"],
        r["camera"],
        r["ccd"],
        v["detector"]["columns"][0],
        v["detector"]["rows"][0],
    ]
    for name, token in k["ids"].items():
        cube = pixels
        if name != "empty":
            center = third if name == "third" else xy[k["host"]]
            response = kernel(grid, v, center + k["offset"])
            dip = amplitude * signal(
                k, t, k["alt"] if name == "other_rate" else k["rate"]
            )
            cube = cube - dip[:, None, None] * response
        file_path = dest / (token + ".npz")
        with io.BytesIO() as out:
            np.savez(
                out,
                cube=cube.astype("f4"),
                t=t,
                xy=xy,
                error=error,
                header=header,
                rate=k["rate"],
            )
            if file_path.exists():
                require(
                    file_path.read_bytes() == out.getvalue(),
                    "original challenge changed",
                )
            else:
                with file_path.open("xb") as f:
                    f.write(out.getvalue())
        os.utime(file_path, (0, 0))
    return "ok"


def generate(root, answers):
    lock = read(HERE / "coverage.json")
    require(lock == coverage(root), "roster or coverage changed")
    models = library(root)
    key = {}
    incoming = json.load(sys.stdin) if answers.name == "-" else None
    for split, digest in read(HERE / "commitments.json").items():
        k = (
            incoming[split]
            if incoming is not None
            else read(answers / f"{split}-key.json")
        )
        require(
            sha(encode(k)) == digest
            and set(k) == {r["field"] for r in roster() if r["split"] == split},
            "answer key",
        )
        key.update(k)
    dest = root / "blind"
    mark = root / "opened.json"
    receipt = dict(coverage=sha(encode(lock)))
    if mark.exists():
        require(
            read(mark) == receipt
            and not (dest / "inputs.json").exists()
            and not (root / "scores").exists(),
            "batch closed",
        )
        partial = {p.stem for p in dest.glob("*.npz")}
        require(
            partial <= {token for k in key.values() for token in k["ids"].values()},
            "unknown ticket",
        )
    else:
        dest.mkdir(mode=0o700)
        save(mark, receipt)
        partial = set()
    cases = {}
    for r, v in zip(roster(), lock["rows"], strict=True):
        require(v["field"] == r["field"], "order")
        k = key[r["field"]]
        state = make(r, v, k, root, models[f"cam{r['camera']}_ccd{r['ccd']}"], dest)
        for token in k["ids"].values():
            cases[token] = dict(state=state)
            if state == "ok":
                cases[token]["sha256"] = sha((dest / (token + ".npz")).read_bytes())
    require(len(cases) == 1024, "case count")
    require(all(cases[token]["state"] == "ok" for token in partial), "case lost")
    print("Original files verified byte for byte:", len(partial), flush=True)
    save(dest / "inputs.json", cases)


if __name__ == "__main__":
    if sys.argv[1] == "draw":
        keys(Path(sys.argv[2]))
    elif sys.argv[1] == "plant":
        generate(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        raise SystemExit("draw KEYDIR | plant ARCHIVE KEYDIR")
