"""Deterministic CoRoT selection. Parse the NASA index as text and never execute it."""

import hashlib, json, os, re, tarfile, sys, time
from pathlib import Path
from urllib.request import Request, urlopen
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

HERE = Path(__file__).resolve().parent
CACHE = Path(os.environ.get("COROT_CACHE", Path.home() / ".cache/forbit-round3-blind"))
NASA = "https://exoplanetarchive.ipac.caltech.edu"
INDEX = NASA + "/bulk_data_download/CoRoT_exoplanet_download.tar.gz"
FIELDS = ("LRa01", "LRa02", "LRc01", "LRc02")
DEV = "EN2_STAR_MON_0102693924_20070203T130553_20070401T235518.fits"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def fetch(path, url, cap):
    if path.is_file():
        return path.read_bytes()
    last = None
    for attempt in range(3):
        try:
            time.sleep(0.5 + 2 * attempt)
            with urlopen(
                Request(
                    url, headers={"User-Agent": "fOrbit observational research 0.3"}
                ),
                timeout=20,
            ) as r:
                data = r.read(cap + 1)
            if len(data) > cap or (
                path.suffix == ".fits" and not data.startswith(b"SIMPLE  ")
            ):
                raise ValueError("not a supported product")
            tmp = path.with_suffix(".download")
            tmp.write_bytes(data)
            tmp.replace(path)
            return data
        except (OSError, ValueError) as ex:
            last = ex
    raise last


def roster():
    CACHE.mkdir(exist_ok=True, parents=True)
    index = CACHE / "index.tar.gz"
    if (
        sha(fetch(index, INDEX, 4_000_000))
        != "f07d9e10ee1acb3e28dcd779f5d1bca4a5c107b0b25ce64509681b144e376b2a"
    ):
        raise ValueError("source list changed")
    with tarfile.open(index) as tf:
        used = {DEV.split("_")[3]}
        for field in FIELDS:
            files = set()
            for item in tf.getmembers():
                if item.name.startswith("corot_exo_" + field + "_wget_"):
                    files.update(
                        re.findall(
                            r"^wget -O (EN2_STAR_MON_[0-9]{10}_[0-9T]+_[0-9T]+\.fits) ",
                            tf.extractfile(item).read().decode(),
                            re.M,
                        )
                    )
            n = 0
            for file in sorted(
                files, key=lambda s: sha(("forbit-corot-v1/" + s).encode())
            ):
                k = file.split("_")[3]
                if k in used:
                    continue
                used.add(k)
                yield field, file
                n += 1
                if n == 48:
                    break
            if n != 48:
                raise ValueError("field incomplete")


def get(pair):
    field, f = pair
    url = NASA + "/data/ETSS/corot_exo/FITSfiles/" + field + "/" + f
    try:
        b = fetch(CACHE / f, url, 32_000_000)
        return dict(field=field, file=f, bytes=len(b), sha256=sha(b))
    except (OSError, ValueError) as e:
        return dict(field=field, file=f, failed=type(e).__name__)


if __name__ == "__main__":
    path = HERE / "sources.json"
    rows = list(roster())
    if not path.exists():
        (HERE / "selection.json").write_text(
            json.dumps(
                dict(
                    roster=rows,
                    source=sha(Path(__file__).read_bytes()),
                    utc=datetime.now(timezone.utc).isoformat(),
                ),
                indent=1,
            )
        )
    else:
        old = json.loads(path.read_bytes())
        if [(x["field"], x["file"]) for x in old] != rows:
            raise ValueError("unexpected archive list")
        rows = [k for k, r in zip(rows, old, strict=True) if "failed" not in r]
    with ThreadPoolExecutor(2) as ex:
        results = []
        for v in ex.map(get, rows):
            results.append(v)
            if len(results) % 16 == 0:
                print(
                    len(results),
                    "processed",
                    sum("failed" in a for a in results),
                    "unavailable",
                    flush=True,
                )
    if not path.exists():
        path.write_text(json.dumps(results, indent=1))
    elif results != [x for x in old if "failed" not in x]:
        raise ValueError("input mismatch")
    print(sum(x.get("bytes", 0) for x in results), "bytes")
