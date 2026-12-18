"""Commit predictions and count opportunities without reading TESS brightness."""

import io
import json
import sys
import zipfile
import zlib
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "independent17")]
import audit

from repeat import read, require, save, sha
from source import replay, setup


def clocks(work):
    row, h, a, signals = setup(work)
    ref = row["ext"]
    require(
        read(work / "visit-metadata.json")["forecast"]
        == [ref[k] for k in ("period", "epoch", "hours")],
        "wrong visit",
    )
    primary, secondary = signals.values()
    phase = (secondary[1] - primary[1]) / primary[0]
    # Preserve the actual 17 originally recorded event windows.
    fit, cov, others = audit.clocks(a, ref, ref["events"])
    with fits.open(work / "fits" / (row["ident"] + ".fits"), memmap=False) as doc:
        clipped = audit.science.timefit(
            replay.transit.series(doc[1].data, "observed"), ref
        )
    if clipped and clipped["fit"]:
        others.append(clipped)
    return {
        "predictions": [
            [float(x["epoch"]), float(x["period"])] for x in [fit, *others]
        ],
        "phase": float(phase),
        "widths": [primary[2], secondary[2]],
        "depth": fit["depth_ppm"],
        "variance": cov,
        "clipped_fit": bool(clipped and clipped["fit"]),
        "position": [h["RA_OBJ"], h["DEC_OBJ"]],
    }


def sources():
    return {
        k: sha(HERE / k)
        for k in (
            "windows.py",
            "Windows.md",
            "source.py",
            "aperture-lock.json",
            "../independent17/audit.py",
            "../../../station/science.py",
        )
    }


def freeze(work):
    spec = clocks(work)
    save(work / "ephemeris.json", spec)
    save(
        HERE / "windows-lock.json",
        {
            "inputs": sha(work / "visit-metadata.json"),
            "forecast": sha(work / "ephemeris.json"),
            "sources": sources(),
        },
    )


def timings(work):
    # On the station, read immutable packed files directly. No cache mutation.
    lock = read(HERE / "windows-lock.json")
    require(
        lock["inputs"] == sha(work / "visit-metadata.json")
        and lock["forecast"] == sha(work / "ephemeris.json")
        and lock["sources"] == sources(),
        "window commitment",
    )
    spec = read(work / "ephemeris.json")
    pos = SkyCoord(*spec["position"], unit="deg")
    meta = read(work / "visit-metadata.json")
    require({int(k[3:]) for k in meta["inputs"]} == set(meta["available"]), "sectors")
    for k, v in sorted(meta["inputs"].items()):
        path = Path.home() / ".local/share/forbit/packed-tess" / v["sha256"]
        blob = zlib.decompress(path.read_bytes())
        require(
            audit.digest(blob) == v["sha256"] and len(blob) == v["bytes"],
            "changed cutout",
        )
        with zipfile.ZipFile(io.BytesIO(blob)) as z:
            (name,) = [n for n in z.namelist() if n.endswith(".fits")]
            with fits.open(io.BytesIO(z.read(name)), memmap=False) as f:
                head = f[1].header
                require(
                    f[0].header["SECTOR"] == int(k[3:])
                    and head["TIMESYS"] == "TDB"
                    and head["TIMEREF"] == "SOLARSYSTEM"
                    and head["TIMEPIXR"] == 0.5,
                    "clock",
                )
                xy = WCS(f[2].header).world_to_pixel(pos)
                require(max(abs(float(x) - 4) for x in xy) < 1, "wrong sky position")
                d = f[1].data
                t = d["TIME"][(d["QUALITY"] == 0) & np.isfinite(d["TIME"])]
                t = t + head["BJDREFI"] + head["BJDREFF"] - audit.BKJD
                require(len(t) > 0 and np.all(np.diff(t) > 0), "cadences")
                yield int(k[3:]), t, float(head["TIMEDEL"])


def opportunity(t, dt, spec, which):
    phase = spec["phase"] if which else 0
    width = spec["widths"][which]
    h, p = spec["predictions"][0]
    j = round((np.median(t) - h) / p - phase) + phase
    require(np.ptp(t) < p / 2, "multiple cycles in one visit")
    cov = spec["variance"]
    err = np.sqrt(cov["epoch_var"] + 2 * j * cov["cross"] + j * j * cov["period_var"])
    center = h + j * p
    # Each omission fit can pivot at a different eclipse. Align by time.
    grid = [
        e + (round((center - e) / period - phase) + phase) * period
        for e, period in spec["predictions"]
    ]
    grid.extend([center - 2 * err, center + 2 * err])
    if max(grid) + width / 2 < t[0] or min(grid) - width / 2 > t[-1]:
        return None
    response = audit.response_depth(t, None, center, width, dt, grid)
    return {
        "expected": round(width / dt),
        "in_core": int(sum(abs(t - center) <= width / 2)),
        "max_shift_hours": round(24 * max(abs(center - x) for x in grid), 2),
        "gain_range": None if response is None else [min(response), max(response)],
    }


def coverage(work):
    out = {}
    for sector, t, dt in timings(work):
        out[str(sector)] = {
            k: opportunity(t, dt, read(work / "ephemeris.json"), j)
            for j, k in enumerate(("primary", "secondary"))
        }
    return out


def summary(rows):
    result = {"sectors": len(rows)}
    for name in ("primary", "secondary"):
        present = [row[name] for row in rows.values() if row[name] is not None]
        result[name] = {
            "overlap": len(present),
            "usable": sum(r["gain_range"] is not None for r in present),
        }
    return result


if __name__ == "__main__":
    if len(sys.argv) == 1:
        print(
            json.dumps(summary(read(HERE / "windows.json")), sort_keys=True, indent=2)
        )
    elif sys.argv[1] == "freeze":
        freeze(Path(sys.argv[2]))
    elif sys.argv[1] == "coverage":
        print(json.dumps(coverage(Path(sys.argv[2])), sort_keys=True, indent=2))
    else:
        raise ValueError("stage")
