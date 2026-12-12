"""Content-addressed local telescope archive. Live downloads only happen here."""

import gzip
import hashlib
import json
import os
import re
import shutil
import tempfile
import time
import zipfile
from datetime import UTC, datetime
from pathlib import Path
from urllib.request import Request, urlopen

from astropy.io import fits

ROOT = Path(
    os.environ.get("FORBIT_HOME")
    or Path(os.environ.get("XDG_DATA_HOME") or (Path.home() / ".local/share"))
    / "forbit"
).resolve()
RAW, URLS, RUNS = [ROOT / d for d in ("raw", "urls", "runs")]
for d in RAW, URLS, RUNS:
    d.mkdir(parents=True, exist_ok=True)

MAST = "https://archive.stsci.edu/hlsps/kbonus-bkg"
MSTARS = (
    MAST + "/catalogs/hlsp_kbonus-bkg_kepler_kepler_mstars-catalog_kepler_v1.0_cat.fits"
)
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+"
KOI = (
    TAP
    + "kepid,kepoi_name,koi_period,koi_disposition,ra,dec+from+cumulative&format=csv"
)
TCE = TAP + "kepid,tce_plnt_num,tce_period,ra,dec+from+q1_q17_dr25_tce&format=csv"


def kbonus(kic):
    key = f"{int(kic):09d}"
    return f"{MAST}/lcs/{key[:4]}/{key}/hlsp_kbonus-bkg_kepler_kepler_kic-{key}_kepler_v1.0_lc.fits"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def utc(stamp=None):
    return datetime.fromtimestamp(stamp or time.time(), UTC).isoformat(
        timespec="seconds"
    )


def write_json(path, value):
    data = json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False, mode="w") as f:
        tmp = f.name
        try:
            f.write(data)
        except Exception:
            os.unlink(tmp)
            raise
    try:
        os.replace(tmp, path)
    except Exception:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise


def pointer(url):
    return URLS / hashlib.sha256(url.encode()).hexdigest()


def validate(path, kind):
    if kind == "fits":
        with fits.open(path, memmap=False) as hdus:
            hdus.verify("exception")
            for hdu in hdus:
                if hdu.verify_checksum() == 0 or hdu.verify_datasum() == 0:
                    raise ValueError("invalid FITS checksum")
                if hdu.size:
                    _ = hdu.data.shape
    elif kind == "json":
        obj = json.loads(path.read_bytes())
        if "signature" not in obj or "error" in obj:
            raise ValueError("invalid JPL response")
    elif kind == "csv":
        with path.open() as f:
            if (
                not f.readline().startswith(("kepid,", "in_row_id,"))
                or not f.readline()
            ):
                raise ValueError("empty or invalid catalogue")
    elif kind == "zip":
        with zipfile.ZipFile(path) as z:
            if not z.namelist():
                raise ValueError("empty zip archive")
    elif kind in ("table", "text"):
        head = path.read_bytes()[:200].lstrip().lower()
        if not head or head.startswith((b"<!doctype", b"<html")):
            raise ValueError(f"invalid {kind} response")
    elif kind == "kepler_tpf":
        head = path.read_bytes()[:8]
        if len(head) < 6:
            raise ValueError("empty TPF file")
        if head[:2] == b"\x1f\x8b":
            with gzip.open(path, "rb") as gz:
                if not gz.read(6).startswith(b"SIMPLE"):
                    raise ValueError("invalid gzipped TPF")
        elif not head.startswith(b"SIMPLE"):
            raise ValueError("invalid TPF")


def ingest(path, url, kind):
    validate(path, kind)
    digest = sha(path)
    raw = RAW / digest
    item = {
        "url": url,
        "sha256": digest,
        "bytes": path.stat().st_size,
        "accessed": utc(path.stat().st_mtime),
    }
    if not raw.exists() or sha(raw) != digest:
        path.replace(raw)
    write_json(pointer(url), item)
    return item


def get(url, kind="fits", refresh=False):
    record = pointer(url)
    if record.is_file() and not refresh:
        item = json.loads(record.read_text())
        digest = item.get("sha256", "")
        if not isinstance(digest, str) or not re.fullmatch(r"[a-f0-9]{64}", digest):
            raise ValueError(f"Invalid cached digest for {url}. Retry with --refresh.")
        path = RAW / digest
        if item["url"] != url or not path.is_file() or sha(path) != digest:
            raise ValueError(
                f"Cache failed SHA-256 check for {url}. Retry with --refresh."
            )
        return item
    for attempt in range(3):
        if shutil.disk_usage(ROOT).free < 2 * 1024**3:
            raise OSError("Less than 2 GiB free. Download paused.")
        with tempfile.NamedTemporaryFile(dir=RAW, delete=False) as temp:
            path = Path(temp.name)
        try:
            with (
                urlopen(
                    Request(
                        url,
                        headers={"User-Agent": "fOrbit/0.1 (local astronomy research)"},
                    ),
                    timeout=180,
                ) as reply,
                path.open("wb") as f,
            ):
                while chunk := reply.read(256 * 1024):
                    if f.tell() + len(chunk) > 128 * 1024**2:
                        raise ValueError("Object over 128 MiB")
                    f.write(chunk)
                size = reply.headers.get("Content-Length")
                if size and f.tell() != int(size):
                    raise OSError("Incomplete download")
            return ingest(path, url, kind)
        except (OSError, ValueError):
            if attempt == 2:
                raise
            time.sleep(3 * (attempt + 1))
        finally:
            path.unlink(missing_ok=True)
