"""Acquire opaque TESS archives and seal detector geometry before inspecting FLUX."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import io
from pathlib import Path
import shutil
import sys
import time
from urllib.error import HTTPError
from urllib.request import Request, urlopen
import zipfile

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "where24"))
from capture import CAP, coordinates, encode, read, require, save, sha, unpack, url
from footprint import check_header


def roster():
    rows = read(HERE / "roster.json")["rows"]
    require(
        len(set(r["field"] for r in rows)) == len(rows) == 256,
        "duplicate or missing field",
    )
    require(Counter(r["split"] for r in rows) == {"cal": 64, "test": 192}, "split")
    return rows


def file(folder, r):
    return folder / (r["field"] + ".zip")


def acquire(folder):
    sys.path.insert(0, str(HERE.parents[1] / "station"))
    from common import archive_budget, ROOT
    from archive_space import usage, permits_download, GIB

    require(
        folder.resolve() == ROOT.resolve() / "compare25" and not folder.is_symlink(),
        "station archive",
    )
    require(
        permits_download(
            usage(ROOT, fresh=True) + 2 * GIB, shutil.disk_usage(ROOT).free, bulk=True
        ),
        "storage pause",
    )
    folder.mkdir(mode=0o700, exist_ok=True)
    require(not (folder / "coverage.json").exists(), "sealed")
    digest = sha((HERE / "roster.json").read_bytes())
    mark = folder / "roster.sha256"
    if not mark.exists():
        with mark.open("x") as f:
            f.write(digest)
    require(mark.read_text() == digest, "roster changed")

    def fetch(r):
        dest = file(folder, r)
        if dest.exists():
            return True
        address = url(r, r["sector"])
        for retry in range(3):
            try:
                with (
                    archive_budget(address),
                    urlopen(
                        Request(address, headers={"User-Agent": "fOrbit/1.0 research"}),
                        timeout=90,
                    ) as res,
                ):
                    payload = res.read(CAP + 1)
                require(len(payload) <= CAP, "size")
                unpack(payload)
                with dest.open("xb") as f:
                    f.write(payload)
                return True
            except HTTPError as exc:
                print(r["field"], exc.code, flush=True)
                if exc.code == 429:
                    raise
                if 400 <= exc.code < 500:
                    return False
            except (OSError, ValueError, zipfile.BadZipFile) as exc:
                print(r["field"], type(exc).__name__, flush=True)
            time.sleep(4 * (retry + 1))
        return False

    with ThreadPoolExecutor(3) as pool:
        count = 0
        for i, success in enumerate(pool.map(fetch, roster()), 1):
            count += success
            if not i % 16:
                print(count, "of", i, flush=True)


def geometry(f, r):
    s = r["sector"]
    detector = check_header(f[1].header)
    for axis in ("columns", "rows"):
        detector[axis] = list(detector[axis])
    require(detector["full_imaging"], "detector edge")
    pair = dict(coords=[dict(star, pmra=None, pmdec=None) for star in r["coords"]])
    geo, t, idx = coordinates(f, pair, s)
    require(geo["camera"] == r["camera"] and geo["ccd"] == r["ccd"], "wrong detector")
    require(np.max(np.abs(np.array(geo["positions"]) - 4)) <= 2.25, "edge of aperture")
    require(
        f[1].header["TTYPE5"] == "FLUX" and f[1].header["TUNIT5"] == "e-/s", "units"
    )
    return dict(geo, detector=detector), t, idx


def visit(folder, r):
    item = dict(field=r["field"], url=url(r, r["sector"]), state="missing")
    p = file(folder, r)
    if p.exists():
        payload = p.read_bytes()
        item["archive"] = sha(payload)
        raw = unpack(payload)
        item["product"] = sha(raw)
        with fits.open(io.BytesIO(raw), memmap=False) as f:
            try:
                item.update(geometry(f, r)[0])
            except (KeyError, ValueError, IndexError) as e:
                item.update(state="invalid", reason=str(e)[:80])
    return item


def coverage(folder):
    return dict(
        roster=sha((HERE / "roster.json").read_bytes()),
        rows=[visit(folder, r) for r in roster()],
    )


if __name__ == "__main__":
    _, mode, root = sys.argv
    folder = Path(root)
    if mode == "acquire":
        acquire(folder)
    elif mode == "lock":
        doc = coverage(folder)
        save(folder / "coverage.json", doc)
        print(
            sha(encode(doc)), Counter(r.get("reason", r["state"]) for r in doc["rows"])
        )
    else:
        raise SystemExit("acquire|lock DIR")
