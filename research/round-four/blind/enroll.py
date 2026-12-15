"""Pick a fixed-size, disjoint LRc03 roster before making any challenge inputs."""

from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import sys
import tarfile

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
PREV = HERE.parents[1] / "round-three/blind"
sys.path[:0] = [str(HERE.parent), str(PREV)]
import acquire
import population
from power import design, digest, preflight, require

PLAN = json.loads((HERE / "plan.json").read_bytes())
OLD = json.loads((PREV / "sources.json").read_bytes())
OLD_CACHE = acquire.CACHE
CACHE = Path(os.getenv("COROT4_CACHE", Path.home() / ".cache/forbit-round4"))
acquire.CACHE = CACHE
FIELD = "LRc03"
BATCH = 12


def rid(filename):
    return filename.split("_")[3]


SPENT = {rid(x["file"]) for x in OLD} | {rid(acquire.DEV)}


def roster():
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / "index.tar.gz"
    if not path.exists() and (OLD_CACHE / path.name).exists():
        path = OLD_CACHE / path.name
    index = acquire.fetch(path, acquire.INDEX, 4_000_000)
    require(acquire.sha(index) == "f07d9e10ee1acb3e28dcd779f5d1bca4a5c107b0b25ce64509681b144e376b2a",
            "archive listing changed")
    with tarfile.open(path) as tf:
        text = tf.extractfile("corot_exo_LRc03_wget_part1.bat").read().decode()
    files = re.findall(r"^wget -O (EN2_STAR_MON_[0-9]{10}_[0-9T]+_[0-9T]+\.fits) ", text, re.M)
    seen = SPENT.copy()
    selected = []
    for name in sorted(set(files), key=lambda f: digest(["forbit-lrc03-1", f])):
        if rid(name) not in seen:
            selected.append(name)
            seen.add(rid(name))
    require(len(selected) >= 1152, "short archive listing")
    return selected[:1152]


def direction(f):
    h = fits.getheader(f)
    a, d = np.radians([float(h.get(k, "nan")) for k in ("ALPHA", "DELTA")])
    if np.isfinite(a + d) and abs(d) <= np.pi / 2:
        return np.array([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])


def prior():
    coords = []
    for row in OLD:
        f = OLD_CACHE / row["file"]
        require(acquire.sha(f.read_bytes()) == row["sha256"], "restore round-three inputs first")
        v = direction(f)
        require(v is not None, "missing prior coordinates")
        coords.append(v)
    return coords


def admit(row, coords):
    if "failed" in row:
        return "archive"
    f = CACHE / row["file"]
    require(acquire.sha(f.read_bytes()) == row["sha256"], "unverified background")
    v = direction(f)
    if v is None:
        return "coordinates"
    if np.any(np.array(coords) @ v >= np.cos(np.radians(0.05))):
        return "neighbour"
    if population.extract(f) is None:
        return "coverage"
    coords.append(v)
    return "eligible"


def enroll():
    require(design(PLAN)["powered"], "inadequate planned power")
    coords, files = prior(), roster()
    out = HERE / "sources.json"
    old = json.loads(out.read_bytes()) if out.exists() else None
    rows, hosts = [], []
    with ThreadPoolExecutor(3) as pool:
        for j in range(0, len(files), BATCH):
            batch = files[j:j + BATCH]
            def fetch(name):
                if old and "failed" in old[files.index(name)]:
                    return {k: v for k, v in old[files.index(name)].items() if k != "status"}
                return acquire.get((FIELD, name))
            for f, row in zip(batch, pool.map(fetch, batch), strict=True):
                require(row["file"] == f and row["field"] == FIELD, "wrong archive row")
                if len(hosts) == PLAN["samples"]["hosts"]:
                    status = "surplus"
                else:
                    status = admit(row, coords)
                if status == "eligible":
                    hosts.append(rid(f))
                rows.append(dict(row, status=status))
            print(len(rows), len(hosts), flush=True)
            if len(hosts) == PLAN["samples"]["hosts"]:
                break
    report = preflight(PLAN, {"hosts": hosts}, SPENT)
    if old is None:
        with out.open("x") as fp:
            json.dump(rows, fp, indent=1)
    else:
        require(old == rows, "enrollment changed")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    enroll()
