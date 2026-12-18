"""Aperture diagnostics for the one eligible row. Keep source identities private."""

import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import repeat
from repeat import read, replay, require, save, sha

vet = replay.vetting


def stamps(work):
    require(
        sha(work / "files/catalog.json") == read(HERE / "products.json")["directory"],
        "list",
    )
    specs = read(work / "products.json")
    expected = {
        path
        for group in read(work / "files/catalog.json")["origin"].values()
        for path in group["files"]
    }
    require(specs.keys() == expected, "products")
    hashes = {}
    for url, spec in specs.items():
        folder = "pixels" if url.endswith(".gz") else "standard"
        path = work / folder / url.split("/")[-1]
        require(
            sha(path) == spec["digest"] and path.stat().st_size == spec["size"], "input"
        )
        hashes[path] = spec["digest"]
    return hashes


def setup(work):
    repeat.verify("report")
    require(repeat.report()["follow"] == [1], "membership")
    row = repeat.frame(work)[0]
    path = work / "fits" / (row["ident"] + ".fits")
    ext = row["ext"]
    p, h, d = ext["period"], ext["epoch"], ext["hours"] / 24
    with fits.open(path, memmap=False) as doc:
        header = doc[0].header
        a = vet.samples(doc[1].data)
    early = a[4] <= 11
    out = abs((a[0] - h + p / 2) % p - p / 2) > 1.25 * d
    phase, width = vet.secondary_phase(a[:, early & out], p, d, h)
    clocks = {"primary": [p, h, d], "secondary": [p, h + p * phase, width]}
    return row, header, a, clocks


def design(work):
    row, header, _a, clocks = setup(work)
    require(int(header["TPFORG"]) != row["kic"], "target identity")
    stamps(work)
    return {
        "sources": {
            name: sha(HERE / name)
            for name in (
                "source.py",
                "Apertures.md",
                "products.json",
                "join.json",
                "../../../station/follow.py",
            )
        },
        "files": sha(work / "products.json"),
        "clocks": repeat.seal([clocks]),
    }


def checked(path, owner, kind):
    with fits.open(path, memmap=False) as doc:
        head = doc[1].header
        require(doc[0].header["KEPLERID"] == owner and doc[1].name == kind, "identity")
        require(
            head["BJDREFI"] == 2454833
            and head["BJDREFF"] == 0
            and head["TIMESYS"] == "TDB"
            and head["TIMEREF"] == "SOLARSYSTEM"
            and head["TIMEPIXR"] == 0.5,
            "time axis",
        )
        if kind == "LIGHTCURVE":
            # Include the data words even for products lacking DATASUM.
            raw = path.read_bytes()
            for hdu in doc:
                info = hdu.fileinfo()
                end = info["datLoc"] + info["datSpan"]
                data = np.frombuffer(raw[info["hdrLoc"] : end], dtype=">u4")
                s = int(data.sum(dtype=np.uint64))
                while s >> 32:
                    s = (s >> 32) + (s & 0xFFFFFFFF)
                require(s == 0xFFFFFFFF and "CHECKSUM" in hdu.header, "bad checksum")
            require(end == len(raw), "file size")
        return int(doc[0].header["QUARTER"]), doc[1].data["CADENCENO"].copy()


def image(path, owner, star, clock):
    import follow

    p, h, d = clock
    with fits.open(path, memmap=False) as f:
        pos = SkyCoord(f[0].header["RA_OBJ"], f[0].header["DEC_OBJ"], unit="deg")
        wcs = WCS(f[2].header)
    # This routine also verifies the whole HDU checksum in the pixel product.
    obs = follow.pixel(
        {
            "period": p,
            "epoch": h,
            "hours": 24 * d,
            "ra": star.ra.deg,
            "dec": star.dec.deg,
            "original_target": owner,
        },
        path.read_bytes(),
    )
    a = obs["offset"]
    b = None
    if a is not None:
        coord = wcs.pixel_to_world(*obs["centroid"])
        b = round(float(pos.separation(coord).arcsec), 2)
    return {
        "events": obs["events"],
        "covered": obs["covered"],
        "offset": a,
        "origin_offset": b,
        "separation": round(float(pos.separation(star).arcsec), 2),
    }


def measure(work):
    require(
        design(work) == read(HERE / "aperture-lock.json"), "changed aperture experiment"
    )
    row, header, a, clocks = setup(work)
    owner = int(header["TPFORG"])
    pos = SkyCoord(header["RA_OBJ"], header["DEC_OBJ"], unit="deg")
    p, h, d = clocks["primary"]
    w = clocks["secondary"][2]
    phase = (clocks["secondary"][1] - h) / p
    paired = {}
    for key, shift, width in (
        ("main", 0, d),
        ("first", 1 / 3, d),
        ("second", 2 / 3, d),
        ("fitted", phase, w),
    ):
        paired[key] = [
            vet.depths(a[:, mask], p, width, h + shift * p, True)
            for mask in (a[4] <= 11, a[4] > 11)
        ]
    files = {}
    for path in stamps(work):
        pixel = path.name.endswith(".gz")
        quarter, cad = checked(path, owner, "TARGETTABLES" if pixel else "LIGHTCURVE")
        group = files.setdefault(quarter, {})
        require(pixel not in group, "duplicate product")
        group[pixel] = path, cad
    require(set(files) == set(range(18)), "missing quarters")
    result = []
    for q, group in sorted(files.items()):
        light, c1 = group[False]
        stamp, c2 = group[True]
        require(np.array_equal(c1, c2), "different cadences")
        obs = {k: image(stamp, owner, pos, v) for k, v in clocks.items()}
        obs["aperture"] = []
        for event in row["ext"]["events"]:
            if event["quarter"] != q:
                continue
            try:
                outcome = replay.aperture(light, stamp, owner, event, d)
            except ValueError as e:
                if str(e) not in {"sparse archived event", "no common aperture"}:
                    raise
                outcome = {"missing": str(e)}
            obs["aperture"].append(outcome)
        result.append(obs)
    require(
        sum(len(r["aperture"]) for r in result) == len(row["ext"]["events"]),
        "lost event",
    )
    return {"phases": paired, "secondary_phase": round(phase, 6), "quarters": result}


def summary(doc):
    records = doc["quarters"]
    require(len(records) == 18, "quarters")
    out = {}
    for key in ("primary", "secondary"):
        items = [r[key] for r in records]
        usable = [
            r for r in items if r["covered"] and r["events"] and r["offset"] is not None
        ]
        out[key] = {
            "events": sum(r["events"] for r in items),
            "covered_quarters": sum(r["covered"] for r in items),
            "measured_quarters": len(usable),
            "nearer_faint": sum(r["offset"] < r["origin_offset"] for r in usable),
        }
        for field in ("offset", "origin_offset", "separation"):
            out[key][field] = (
                round(float(np.median([r[field] for r in usable])), 2)
                if usable
                else None
            )
    pairs = [v for r in records for v in r["aperture"]]
    ok = [v for v in pairs if "missing" not in v]
    out["standard"] = {
        "planned": len(pairs),
        "measured": len(ok),
        "both_dim": sum(v["pdc"] and v["sap"] for v in ok),
    }
    return out


if __name__ == "__main__":
    if len(sys.argv) == 1:
        doc = read(HERE / "apertures.json")
        print(json.dumps(summary(doc), sort_keys=True, indent=2))
    elif sys.argv[1] == "freeze":
        save(HERE / "aperture-lock.json", design(Path(sys.argv[2])))
    elif sys.argv[1] == "measure":
        with tempfile.TemporaryDirectory() as scope:
            os.environ["FORBIT_HOME"] = scope
            save(HERE / "apertures.json", measure(Path(sys.argv[2])))
    else:
        raise ValueError("stage")
