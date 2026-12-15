"""Quarantine position-only Gaia DR3 cones separately from the observation files."""

import json
import math
import sys
from pathlib import Path
from urllib.parse import urlencode

sys.path.insert(0, str(Path(__file__).resolve().parent))
from collect import VIZ, save, sha, store, verify
from pixels import transfer


def cone(folder, r):
    url = (
        VIZ
        + "I/355/gaiadr3&"
        + urlencode(
            {
                "-c": f"{r['ra']:.6f} {r['dec']:+.6f}",
                "-c.rs": "130",
                "-out": "Source,RA_ICRS,DE_ICRS,e_RA_ICRS,e_DE_ICRS,pmRA,e_pmRA,pmDE,e_pmDE,Gmag",
                "-out.max": "5000",
            }
        )
    )
    path, b = transfer(folder, url, ".tsv", 3000000)
    lines = b.decode().splitlines()
    i = next(i for i, v in enumerate(lines) if v.startswith("Source\t"))
    keys = lines[i].split("\t")
    x = []
    for line in lines[i + 3 :]:
        if not line.strip():
            break
        x.append(dict(zip(keys, (t.strip() for t in line.split("\t")), strict=True)))
    if not x or len(x) >= 5000 or b"#ERROR" in b:
        raise ValueError("missing or truncated cone")
    # Metadata-only consistency check, never a positive identity decision.
    # Approximate year-2000 location neglects parallax and perspective acceleration.
    near = []
    for star in x:
        if not star["Source"].isdecimal():
            raise ValueError("invalid Gaia source")
        if not star["pmRA"] or not star["pmDE"]:
            continue
        offset_ra = (
            ((float(star["RA_ICRS"]) - r["ra"] + 180) % 360 - 180)
            * math.cos(math.radians(r["dec"]))
            * 3600
        )
        offset_dec = (float(star["DE_ICRS"]) - r["dec"]) * 3600
        delta = math.hypot(
            offset_ra - 0.016 * float(star["pmRA"]),
            offset_dec - 0.016 * float(star["pmDE"]),
        )
        if delta <= 2:
            near.append(star["Source"])
    store(path, b)
    expected = {t[2].split()[-1] for t in r.get("ephemerides", []) if t[2]}
    return {
        "file": path.name,
        "sha256": sha(b),
        "sources": len(x),
        "nearby_with_motion": len(near),
        "unique_expected": len(near) == 1 and expected == set(near),
    }


def collect(root, scenes, count, offline=False):
    folder = root / "pilot"
    if not offline:
        folder.mkdir(exist_ok=True)
    manifest = folder / "anchors.json"
    data = json.loads(manifest.read_bytes()) if manifest.exists() else {}
    wanted = set()
    for role in ("binary", "planet"):
        selected = [
            r for r in scenes if r["role"] == role and abs(r["latitude"]) >= 60
        ][:count]
        for r in selected:
            wanted.add(r["source"])
            if r["source"] in data:
                item = data[r["source"]]
                if item["role"] != role:
                    raise ValueError("anchor group changed")
                if "file" in item:
                    verify(folder, item)
                continue
            if offline:
                raise ValueError("missing anchor")
            try:
                result = cone(folder, r)
            except (ValueError, StopIteration, OSError, KeyError) as exc:
                result = {"error": type(exc).__name__}
            data[r["source"]] = dict(role=role, **result)
            save(folder / "anchors.json", data)
    if set(data) != wanted:
        raise ValueError("unexpected anchor entries")
    return {
        "cones": sum("file" in x for x in data.values()),
        "unique_motion_match": sum(
            x.get("nearby_with_motion") == 1 for x in data.values()
        ),
        "agrees_nasa_id": sum(x.get("unique_expected", False) for x in data.values()),
    }


def dr11(root, scenes, offline=False):
    """Get spectrum IDs and dated velocities directly, independent of table row order."""
    import numpy as np
    from collect import RAD, sky, valid

    folder = root / "spectra"
    if not offline:
        folder.mkdir(exist_ok=True)
    targets = {r["source"]: r for r in scenes if r["role"] == "binary"}
    names = sorted(targets)
    batches = []
    spectra = {}
    for i in range(0, len(names), 22):
        batch = names[i : i + 22]
        cols = "ObsID,Target,MJD,GaiaDR3,RAJ2000,DEJ2000,RV,e_RV,offsets"
        url = (
            VIZ
            + "V/162/dr11sl&"
            + urlencode(
                {"Target": "," + ",".join(batch), "-out.max": "5000", "-out": cols}
            )
        )
        if offline and not (folder / (sha(url.encode()) + ".tsv")).is_file():
            raise ValueError("missing spectra")
        path, b = transfer(folder, url, ".tsv", 1500000)
        lines = b.decode().splitlines()
        head = cols.replace(",", "\t")
        if head not in lines or b"#ERROR" in b:
            raise ValueError("missing LAMOST DR11 spectra")
        count = 0
        for line in lines[lines.index(head) + 3 :]:
            if not line.strip():
                break
            x = dict(
                zip(cols.split(","), (v.strip() for v in line.split("\t")), strict=True)
            )
            count += 1
            if (
                x["Target"] not in batch
                or not x["ObsID"].isdecimal()
                or x["ObsID"] in spectra
            ):
                raise ValueError("unexpected LAMOST spectrum")
            t = targets[x["Target"]]
            if (
                x["offsets"] != "0"
                or np.linalg.norm(
                    sky(x["RAJ2000"], x["DEJ2000"]) - sky(t["ra"], t["dec"])
                )
                > 2 * RAD
            ):
                continue
            if not 55858 <= int(x["MJD"]) <= 60110 or not valid(
                {"RVel": x["RV"], "e_RVel": x["e_RV"]}
            ):
                continue
            spectra[x["ObsID"]] = x
        if count >= 5000:
            raise ValueError("truncated LAMOST spectra")
        store(path, b)
        batches.append({"file": path.name, "sha256": sha(b), "rows": count})
        if not offline:
            print(
                "DR11 batches", len(batches), "usable records", len(spectra), flush=True
            )
    by_name = {}
    for x in spectra.values():
        by_name.setdefault(x["Target"], []).append(x)
    dates = [len({e["MJD"] for e in v}) for v in by_name.values()]
    manifest = folder / "spectra.json"
    expected = {"receipts": batches, "spectra": spectra}
    if manifest.exists() and json.loads(manifest.read_bytes()) != expected:
        raise ValueError("spectra changed")
    if not offline:
        save(manifest, expected)
    return {
        "spectra": len(spectra),
        "hosts": len(by_name),
        "two_dates": sum(x >= 2 for x in dates),
        "eight_dates": sum(x >= 8 for x in dates),
        "multiple_gaia_ids": sum(
            len({x["GaiaDR3"] for x in visits if x["GaiaDR3"]}) > 1
            for visits in by_name.values()
        ),
    }
