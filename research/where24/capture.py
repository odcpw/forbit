"""Acquire two TESScut visits. Lock projection and cadence masks without reading a flux column."""

import io
import json
import hashlib
import sys
import time
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import HTTPError
from concurrent.futures import ThreadPoolExecutor
import zipfile

import astropy
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
N = 9
CAP = 5_000_000


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def encode(d):
    return (json.dumps(d, sort_keys=True, allow_nan=False, indent=1) + "\n").encode()


def save(p, d):
    with p.open("xb") as f:
        f.write(encode(d))


def read(p):
    return json.loads(p.read_bytes())


def registration():
    files = (
        "Protocol.md",
        "fields.json",
        "slice.adql",
        "stars.adql",
        "select_fields.py",
        "capture.py",
        "localize.py",
        "report.py",
    )
    return dict(
        inputs={x: sha((HERE / x).read_bytes()) for x in files},
        software=dict(
            python=sys.version.split()[0],
            numpy=np.__version__,
            scipy=scipy.__version__,
            astropy=astropy.__version__,
        ),
    )


def fields():
    require(read(HERE / "registration.json") == registration(), "plan changed")
    rows = read(HERE / "fields.json")["cases"]
    require(len({r["field"] for r in rows}) == len(rows) == 32, "field count")
    for r in rows:
        i, j = r["sectors"]
        require(
            1 <= i < j <= 13 and 3 <= j - i <= 5 and len(r["coords"]) == 2,
            "visit or pair",
        )
    return rows


def path(folder, r, s):
    return folder / f"{r['field']}-{s:02}.zip"


def url(r, s):
    a, d = r["mid"]
    return f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={a:.7f}&dec={d:.7f}&x={N}&y={N}&units=px&sector={s}"


def unpack(blob):
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        files = [item for item in z.infolist() if item.filename.endswith(".fits")]
        require(
            len(files) == 1 and files[0].file_size <= 12_000_000, "unexpected cutout"
        )
        return z.read(files[0])


def acquire(folder):
    sys.path.insert(0, str(HERE.parents[1] / "station"))
    from common import archive_budget, ROOT
    from archive_space import usage, permits_download, GIB
    import shutil

    rows = fields()
    require(
        folder.resolve() == ROOT.resolve() / "where24" and not folder.is_symlink(),
        "station archive required",
    )
    require(
        permits_download(
            usage(ROOT, fresh=True) + GIB, shutil.disk_usage(ROOT).free, bulk=True
        ),
        "archive hold",
    )
    token = dict(registration=sha((HERE / "registration.json").read_bytes()))
    if not folder.exists():
        folder.mkdir(mode=0o700)
        save(folder / "run.json", token)
    require(
        read(folder / "run.json") == token and not (folder / "coverage.json").exists(),
        "closed batch",
    )

    def one(item):
        r, s = item
        dest = path(folder, r, s)
        if dest.exists():
            return True
        address = url(r, s)
        for i in range(3):
            try:
                with (
                    archive_budget(address),
                    urlopen(
                        Request(address, headers={"User-Agent": "fOrbit/1.0 research"}),
                        timeout=90,
                    ) as f,
                ):
                    b = f.read(CAP + 1)
                require(len(b) <= CAP, "oversize")
                unpack(b)
                with dest.open("xb") as stream:
                    stream.write(b)
                return True
            except HTTPError as e:
                print("HTTP", e.code, r["field"], s, flush=True)
                if e.code == 429:
                    raise
                if 400 <= e.code < 500:
                    return False
            except (OSError, ValueError, zipfile.BadZipFile) as e:
                print(type(e).__name__, r["field"], s, flush=True)
            time.sleep(3 * (i + 1))
        return False

    jobs = [(r, s) for r in rows for s in r["sectors"]]
    with ThreadPoolExecutor(2) as pool:
        done = 0
        for i, ok in enumerate(pool.map(one, jobs), 1):
            done += ok
            if i % 8 == 0:
                print(done, "received from", i, "requests", flush=True)


def projection(w, star, epoch):
    dt = (epoch + 2457000 - 2451545) / 365.25 - 16
    a = star["ra"] + (star["pmra"] or 0) * dt / 3.6e6 / np.cos(np.radians(star["dec"]))
    d = star["dec"] + (star["pmdec"] or 0) * dt / 3.6e6
    return np.array(w.world_to_pixel_values(a, d), dtype=float)


def coordinates(f, r, s):
    h = f[1].header
    require(
        f[0].header["SECTOR"] == s
        and h["TELESCOP"] == "TESS"
        and h["TIMEUNIT"] == "d"
        and h["TIMEREF"] == "SOLARSYSTEM"
        and h["TIMESYS"] == "TDB"
        and h["BJDREFI"] == 2457000
        and h.get("BJDREFF", 0) == 0
        and h.get("TIMEZERO", 0) == 0
        and abs(h["TIMEDEL"] * 48 - 1) < 0.0001,
        "identity or time",
    )
    t = f[1].data["TIME"].astype(float)
    idx = np.flatnonzero((f[1].data["QUALITY"] == 0) & np.isfinite(t))
    t = t[idx]
    require(
        len(t) >= 600 and np.ptp(t) >= 17 and np.all(np.diff(t) > 0),
        "insufficient times",
    )
    w = WCS(f[2].header)
    require(w.pixel_shape == (N, N), "bad stamp")
    xy = np.array([projection(w, star, np.median(t)) for star in r["coords"]])
    require(
        np.isfinite(xy).all() and xy.min() >= 1 and xy.max() <= N - 2, "pair outside"
    )
    require(np.linalg.norm(xy.mean(axis=0) - (N - 1) / 2) < 1.5, "wrong pointing")
    delta = xy[1] - xy[0]
    return (
        dict(
            state="ready",
            cadences=len(t),
            rows=sha(idx.astype("<i4").tobytes()),
            times=sha(t.astype("<f8").tobytes()),
            positions=xy.tolist(),
            angle=float(np.degrees(np.arctan2(delta[1], delta[0]))),
            camera=int(f[0].header["CAMERA"]),
            ccd=int(f[0].header["CCD"]),
        ),
        t,
        idx,
    )


def coverage(folder):
    entries = []
    for r in fields():
        visits = []
        for s in r["sectors"]:
            p = path(folder, r, s)
            meta = dict(sector=s, url=url(r, s), state="unavailable")
            if p.is_file():
                payload = p.read_bytes()
                meta.update(archive=sha(payload))
                try:
                    raw = unpack(payload)
                    meta["product"] = sha(raw)
                    with fits.open(io.BytesIO(raw), memmap=False) as f:
                        meta.update(coordinates(f, r, s)[0])
                except (
                    KeyError,
                    IndexError,
                    OSError,
                    zipfile.BadZipFile,
                    ValueError,
                ) as exc:
                    meta.update(state="invalid", reason=str(exc)[:80])
            visits.append(meta)
        entry = dict(field=r["field"], visits=visits)
        if all(v["state"] == "ready" for v in visits):
            delta = abs((visits[1]["angle"] - visits[0]["angle"] + 180) % 360 - 180)
            entry.update(rotation=delta)
        entries.append(entry)
    return dict(
        rows=entries, registration=sha((HERE / "registration.json").read_bytes())
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["register"]:
        save(HERE / "registration.json", registration())
    elif len(sys.argv) == 3 and sys.argv[1] == "acquire":
        acquire(Path(sys.argv[2]))
    elif len(sys.argv) == 3 and sys.argv[1] == "lock":
        folder = Path(sys.argv[2])
        doc = coverage(folder)
        save(folder / "coverage.json", doc)
        print(
            "fields with geometry",
            sum("rotation" in x for x in doc["rows"]),
            sha(encode(doc)),
        )
    else:
        raise SystemExit("register | acquire DIR | lock DIR")
