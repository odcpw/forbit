"""Acquire chronological TESS sectors for the six previous ExoClock controls."""

import argparse
import gzip
import io
import json
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parents[1] / "round-seven" / "physical"
sys.path.insert(0, str(PREVIOUS))
import archive
from bridge import read, sha, sky

EARLY = (*range(14, 27), 40, 41, *range(47, 61))
LATE = tuple(range(70, 110))
LIST = "https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{}_lc.sh"
PRODUCT = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
NAME = r"tess\d{13}-s(\d{4})-(\d{16})-\d{4}-s_lc\.fits"
DT = 120 / 86400


def require(ok, message):
    if not ok:
        raise ValueError(message)


def controls(five, six, seven):
    history = seven / "history.json"
    previous = read(PREVIOUS / "coverage.json")
    require(sha(history.read_bytes()) == previous["history"], "history changed")
    refs, ground = archive.check_clocks(six)
    rows = archive.controls(five, six, history, refs, ground)
    require(
        [[r[3], r[4]] for r in rows] == read(seven / "physical/spent.json")
        and archive.forecast(rows) == previous["ground_controls"],
        "previous controls changed",
    )
    # Recover the timing lists independently of the catalogue cycles. Keep
    # only the first entry within six hours of each retained observation.
    for row in rows:
        times = []
        for record in sorted(ground[row[1].replace(" ", "")]):
            if not times or record[0] - times[-1][0] > 0.25:
                times.append(record)
        require(
            times == [row[-1][i] for i in sorted(row[-1])],
            "period-free deduplication disagrees with the previous ground series",
        )
    return rows


def fetch(path, url, download, compressed=False):
    if path.exists():
        return gzip.decompress(path.read_bytes()) if compressed else path.read_bytes()
    require(download, "missing input")
    with urlopen(url, timeout=60) as response:
        data = response.read(10_000_001)
        require(
            0 < len(data) <= 10_000_000
            and len(data) == int(response.headers.get("Content-Length", len(data))),
            "archive length",
        )
    with path.open("xb") as f:
        f.write(gzip.compress(data, mtime=0) if compressed else data)
    return data


def acquire(rows, root, download=False):
    require(not root.resolve().is_relative_to(HERE.parents[2]), "private path required")
    os.umask(0o077)
    if download:
        root.mkdir(parents=True, exist_ok=True)

    def index(sector):
        raw = fetch(
            root / f"sector-{sector}.txt.gz", LIST.format(sector), download, True
        )
        # Treat the bulk scripts strictly as text. Never run them.
        names = {}
        for m in re.finditer(NAME, raw.decode("ascii")):
            require(
                int(m[1]) == sector and names.setdefault(m[2], m[0]) == m[0],
                "ambiguous product",
            )
        require(len(names) >= 9000, "short bulk listing")
        return sha(raw), names

    sectors = EARLY + LATE
    with ThreadPoolExecutor(3) as pool:
        indices = dict(zip(sectors, pool.map(index, sectors), strict=True))
    inputs = []
    for i, row in enumerate(rows):
        tic = f"{int(row[2]):016d}"
        first = [s for s in EARLY if tic in indices[s][1]][:1]
        later = [s for s in LATE if tic in indices[s][1]]
        require(first and later, "incomplete history")
        inputs.extend((i, s, indices[s][1][tic]) for s in first + later)

    def get(entry):
        _, _, name = entry
        raw = fetch(root / name, PRODUCT + name, download)
        return sha(raw)

    with ThreadPoolExecutor(3) as pool:
        hashes = dict(zip(inputs, pool.map(get, inputs), strict=True))
    require(len(set(hashes.values())) == len(inputs), "duplicate observations")
    files = {key[2]: value for key, value in hashes.items()}
    manifests = {str(s): indices[s][0] for s in sectors}
    receipt = sha(json.dumps([files, manifests], sort_keys=True).encode())
    return receipt, hashes


def curve(path, expected, row, sector, kind):
    raw = path.read_bytes()
    require(sha(raw) == expected, "file changed")
    with fits.open(io.BytesIO(raw), memmap=False) as h:
        h.verify("exception")
        end = 0
        for block in h:
            # The products lack DATASUM. Include original header and padding.
            meta = block.fileinfo()
            require(meta["hdrLoc"] == end and "CHECKSUM" in block.header, "HDU layout")
            data = np.frombuffer(
                raw[end : meta["datLoc"] + meta["datSpan"]], dtype=">u4"
            )
            total = int(data.sum(dtype=np.uint64))
            while total > 0xFFFFFFFF:
                total = (total >> 32) + (total & 0xFFFFFFFF)
            require(total == 0xFFFFFFFF, "HDU checksum")
            end = meta["datLoc"] + meta["datSpan"]
        p, hd = h[0].header, h[1].header
        require(
            end == len(raw)
            and p["TELESCOP"] == "TESS"
            and p["SECTOR"] == sector
            and p["TICID"] == int(row[2])
            and sky([(p["RA_OBJ"], p["DEC_OBJ"])])
            .separation(sky([row[3:5]]))
            .arcsec.item()
            <= 5,
            "file identity",
        )
        require(
            hd["TIMESYS"] == "TDB"
            and hd["TIMEREF"] == "SOLARSYSTEM"
            and hd["TIMEUNIT"] == "d"
            and hd["BJDREFI"] + hd.get("BJDREFF", 0) == 2457000
            and hd["TIMEPIXR"] == 0.5
            and abs(hd["TIMEDEL"] - DT) < 1e-8
            and abs(hd["FRAMETIM"] * hd["NUM_FRM"] - 120) < 0.1,
            "unexpected time convention",
        )
        start, stop = hd["TSTART"], hd["TSTOP"]
        a = h[1].data
        t, flux, err = [a[k].astype(float) for k in ("TIME", kind, kind + "_ERR")]
        ok = (a["QUALITY"] == 0) & np.isfinite(t + flux + err) & (err > 0)
    t, flux, err = t[ok], flux[ok], err[ok]
    require(
        len(t) > 100 and start < t[0] < t[-1] < stop and np.min(np.diff(t)) > 0.99 * DT,
        "invalid sampling",
    )
    return start, stop, t, flux, err


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("five", "six", "seven", "root"):
        p.add_argument(n, type=Path)
    p.add_argument("--fetch", action="store_true")
    return p.parse_args()


if __name__ == "__main__":
    a = arguments()
    rows = controls(a.five, a.six, a.seven)
    receipt, products = acquire(rows, a.root, a.fetch)
    for (i, s, name), digest in products.items():
        curve(a.root / name, digest, rows[i], s, "PDCSAP_FLUX")
    print("Products", len(products), "snapshot", receipt)
