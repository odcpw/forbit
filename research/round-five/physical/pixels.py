"""Optional public MAST TESSCut pilot, metadata only. Never run an event fit."""

import io
import json
import math
import time
from zipfile import BadZipFile, ZipFile

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from collect import fetch, rows, save, sha, store, verify

MAST = "https://mast.stsci.edu/tesscut/api/v0.1/"


def transfer(folder, url, suffix, cap):
    path = folder / (sha(url.encode()) + suffix)
    if not path.exists():
        time.sleep(1.25)
    b = fetch(path, url, cap, 55)
    return path, b


def image(folder, row, pick, period, epoch):
    n = int(pick["sector"])
    coords = f"ra={row['ra']:.6f}&dec={row['dec']:.6f}"
    url = MAST + "astrocut?" + coords + f"&x=7&y=7&units=px&sector={n}"
    path, b = transfer(folder, url, ".zip", 6000000)
    with ZipFile(io.BytesIO(b)) as z:
        files = [f for f in z.infolist() if f.filename.endswith(".fits")]
        if len(files) != 1 or files[0].file_size > 20_000_000:
            raise ValueError("cutout size")
        with fits.open(io.BytesIO(z.read(files[0])), memmap=False) as h:
            h.verify("exception")
            if any(
                int(h[0].header[k]) != int(pick[k]) for k in ("sector", "camera", "ccd")
            ):
                raise ValueError("detector")
            w = WCS(h[2].header)
            x, y = w.world_to_pixel_values(row["ra"], row["dec"])
            if not (math.hypot(float(x) - 3, float(y) - 3) <= 1.0):
                raise ValueError("position")
            orient = math.degrees(math.atan2(*w.pixel_scale_matrix[:, 0][::-1]))
            if h[1].header["TIMESYS"] != "TDB" or h[1].data["FLUX"].shape[1:] != (7, 7):
                raise ValueError("schema")
            head = h[1].header
            good = h[1].data["QUALITY"] == 0
            times = h[1].data["TIME"][good] + head["BJDREFI"] + head.get("BJDREFF", 0)
            times = times[np.isfinite(times)]
            if len(times) < 100 or np.any(np.diff(times) <= 0):
                raise ValueError("coverage")
            # Scheduling diagnostic only. Catalogue epoch systems and uncertainties need
            # reconciliation before any event extraction. No flux or depth estimate.
            phase = (times - epoch + period / 2) % period - period / 2
            covered = int(np.count_nonzero(abs(phase) <= min(0.02, 0.05 * period)))
    store(path, b)
    return {
        "name": path.name,
        "sha256": sha(b),
        "sector": n,
        "camera": int(pick["camera"]),
        "ccd": int(pick["ccd"]),
        "orientation_deg": orient,
        "quality_times": len(times),
        "near_nominal_epoch": covered,
    }


def collect(root, scenes, count, offline=False):
    if not 1 <= count <= 20:
        raise ValueError("limited to 20 hosts per group per pilot")
    folder = root / "pilot"
    if not offline:
        folder.mkdir(exist_ok=True)
    binary = {
        r["ID"]: (float(r["Per"]), float(r["t0"]) + 2456000)
        for r in rows(root, "asas.tsv", "table", 35576)
        if r["t0"] and r["Per"]
    }
    samples = {
        role: [r for r in scenes if r["role"] == role and abs(r["latitude"]) >= 60][
            :count
        ]
        for role in ("binary", "planet")
    }
    manifest = folder / "exposures.json"
    cached = json.loads(manifest.read_bytes()) if manifest.exists() else []
    results = []
    for i in range(count):
        for group, targets in samples.items():
            if i >= len(targets):
                continue
            row = targets[i]
            if len(results) < len(cached):
                entry = cached[len(results)]
                if entry["source"] != row["source"] or entry["role"] != group:
                    raise ValueError("pilot changed")
                for image_info in entry["images"]:
                    verify(folder, image_info)
                if "sector_metadata" in entry:
                    verify(folder, entry["sector_metadata"])
                results.append(entry)
                continue
            if offline:
                raise ValueError("missing pilot")
            entry = {"source": row["source"], "role": group, "images": [], "errors": []}
            results.append(entry)
            try:
                coords = f"ra={row['ra']:.6f}&dec={row['dec']:.6f}"
                path, b = transfer(folder, MAST + "sector?" + coords, ".json", 500000)
                sectors = json.loads(b)["results"]
                store(path, b)
                entry["sector_metadata"] = {"name": path.name, "sha256": sha(b)}
                options = sorted(
                    [x for x in sectors if 1 <= int(x["sector"]) <= 26],
                    key=lambda x: int(x["sector"]),
                )
                if len({int(x["sector"]) for x in options}) >= 2:
                    period, epoch = (
                        binary[row["asas"]]
                        if group == "binary"
                        else min(row["ephemerides"])[:2]
                    )
                    for pick in [options[0], options[-1]]:
                        try:
                            entry["images"].append(
                                image(folder, row, pick, period, epoch)
                            )
                        except (
                            ValueError,
                            KeyError,
                            OSError,
                            BadZipFile,
                            TypeError,
                        ) as exc:
                            entry["errors"].append(type(exc).__name__)
                else:
                    entry["errors"].append("insufficient sectors")
            except (ValueError, KeyError, OSError, TypeError) as exc:
                entry["errors"].append(type(exc).__name__)
            if len(entry["images"]) == 2:
                a, b = entry["images"]
                entry["rotation_deg"] = abs(
                    (a["orientation_deg"] - b["orientation_deg"] + 90) % 180 - 90
                )
                entry["rotation_and_window"] = (
                    entry["rotation_deg"] >= 20
                    and a["near_nominal_epoch"] > 0
                    and b["near_nominal_epoch"] > 0
                )
            save(folder / "exposures.json", results)
            print(
                "Pilot hosts processed",
                len(results),
                "cubes",
                sum(len(r["images"]) for r in results),
                flush=True,
            )
    if len(cached) > len(results):
        raise ValueError("unexpected pilot entries")
    return {
        role: {
            "attempted": len(targets),
            "cubes": sum(len(x["images"]) for x in results if x["role"] == role),
            "two_sectors": sum(
                len(x["images"]) == 2 for x in results if x["role"] == role
            ),
            "rotated_near_epoch": sum(
                x.get("rotation_and_window", False)
                for x in results
                if x["role"] == role
            ),
        }
        for role, targets in samples.items()
    }
