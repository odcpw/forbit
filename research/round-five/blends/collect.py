"""Collect multi-sector TESS event images. Do not evaluate or fit the events."""

import argparse
import csv
import fcntl
import hashlib
import json
import math
import os
import re
import secrets
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

SOURCE = (
    "https://zenodo.org/records/15466293/files/"
    "exominerplusplus_catalog_labeled_tces_s1-s67_tess-spoc-2min_complete_1-14-2025_1039.csv"
)
SHA = "8c97e5bff6019cd7bd979e7ad21423448d67299bdf47a98f8510d25db4f197b2"
INDEX = "https://archive.stsci.edu/missions/tess/download_scripts/sector/"
PRODUCT = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
FILENAME = re.compile(r"tess\d{13}-s(\d{4})-s(\d{4})-(\d{16})-\d{5}_dvr\.xml")
LIMITS = {"NEB": 162, "EB": 192, "planet": 220}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def write(path, doc):
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n")
    tmp.replace(path)


def fetch(path, url, validate, cap, offline=False):
    if path.exists():
        raw = path.read_bytes()
        if not 0 < len(raw) <= cap:
            raise ValueError("cached size")
        return raw, validate(raw)
    if offline:
        raise FileNotFoundError("missing cached product")
    time.sleep(0.5)
    with urlopen(
        Request(url, headers={"User-Agent": "fOrbit reserve collection/0.5"}),
        timeout=45,
    ) as f:
        raw = f.read(cap + 1)
        if not 0 < len(raw) <= cap or len(raw) != int(
            f.headers.get("Content-Length", len(raw))
        ):
            raise ValueError("size")
    info = validate(raw)
    tmp = path.with_suffix(".partial")
    tmp.write_bytes(raw)
    tmp.replace(path)
    return raw, info


def label_index(buf):
    if sha(buf) != SHA:
        raise ValueError("unexpected Zenodo file")
    info, classes = defaultdict(list), defaultdict(set)
    for r in csv.DictReader(buf.decode().splitlines()):
        # Never rank by model score, depth, significance or recovery.
        group = {"NEB": "NEB", "EB": "EB", "KP": "planet", "CP": "planet"}.get(
            r["label"]
        )
        if not group:
            continue
        host = r["target_id"]
        classes[host].add(group)
        uid, clock = r["uid"].split("-S")
        if uid != host + "-" + r["tce_plnt_num"]:
            raise ValueError("inconsistent detection ID")
        if "-" not in clock:
            continue
        a, b = map(int, clock.split("-"))
        if not 1 <= a < b <= 67:
            raise ValueError("sector range")
        info[host].append(
            (
                a,
                b,
                int(r["tce_plnt_num"]),
                float(r["tce_period"]),
                float(r["tce_time0bk"]),
            )
        )
    return {
        k: (next(iter(classes[k])), candidates)
        for k, candidates in info.items()
        if len(classes[k]) == 1
    }


def catalogue(data, a, b):
    names = defaultdict(set)
    # The archive's curl files are text indexes, never execute their contents.
    for line in data.decode().splitlines():
        name = line.split("/")[-1].strip()
        m = FILENAME.fullmatch(name)
        if m and (int(m[1]), int(m[2])) == (a, b):
            names[str(int(m[3]))].add(name)
    if not names:
        raise ValueError("no XML products in sector list")
    return names


def select(root, offline):
    _, pool = fetch(root / "labelled.csv", SOURCE, label_index, 10_000_000, offline)
    ranges = sorted({(x[0], x[1]) for _, rows in pool.values() for x in rows})
    indexes, hashes = {}, {}
    for a, b in ranges:
        path = root / f"m{a}-{b}.txt"
        url = INDEX + f"tesscurl_multisector_s{a:04d}-s{b:04d}_dv.sh"
        raw, indexes[a, b] = fetch(
            path, url, lambda d, a=a, b=b: catalogue(d, a, b), 30_000_000, offline
        )
        hashes[path.name] = sha(raw)
    fp = root / "selection.json"
    previous = json.loads(fp.read_bytes()) if fp.exists() else None
    if offline and previous is None:
        raise ValueError("no private selection")
    salt = previous["salt"] if previous else secrets.token_hex(32)
    rows, counts = [], Counter()
    for host in sorted(pool, key=lambda x: sha((salt + x).encode())):
        group, choices = pool[host]
        if counts[group] >= LIMITS[group]:
            continue
        for a, b, event, period, epoch in sorted(
            choices, key=lambda v: (v[0] - v[1], v[0], v[2])
        ):
            files = indexes[a, b].get(host, set())
            if len(files) != 1:
                continue
            rows.append(
                {
                    "host": host,
                    "group": group,
                    "event": event,
                    "period": period,
                    "epoch": epoch,
                    "file": next(iter(files)),
                }
            )
            counts[group] += 1
            break
    selection = {
        "salt": salt,
        "ids": rows,
        "index_sha256": hashes,
        "catalogue_sha256": SHA,
    }
    if previous is None:
        write(fp, selection)
    elif previous != selection:
        raise ValueError("selection or upstream index changed")
    return rows


def inspect(data, item):
    if b"<!DOCTYPE" in data or b"<!ENTITY" in data:
        raise ValueError("unsupported XML")
    root = ET.fromstring(data)
    if (
        root.tag.split("}")[-1] != "dvTargetResults"
        or root.get("simData") != "false"
        or int(root.get("ticId")) != int(item["host"])
    ):
        raise ValueError("different or simulated source")
    ra, dec = (
        float(root.find("{*}" + k).get("value")) for k in ("raDegrees", "decDegrees")
    )
    if not (0 <= ra < 360 and -90 <= dec <= 90):
        raise ValueError("unusable position")
    planets = [
        e
        for e in root.findall("{*}planetResults")
        if int(e.get("planetNumber")) == item["event"]
    ]
    v = {"ra": ra, "dec": dec, "sectors": [], "status": "unmatched_event"}
    if len(planets) != 1:
        return v
    c = planets[0].find("{*}planetCandidate")
    period = float(c.get("orbitalPeriodInDays"))
    epoch = float(c.get("epochTjd"))
    if not (
        period > 0
        and math.isfinite(epoch)
        and math.isclose(item["period"], period, rel_tol=2e-4)
        and abs(math.remainder(epoch - item["epoch"], period)) <= 0.02 * period
    ):
        return v
    m = FILENAME.fullmatch(item["file"])
    for d in planets[0].findall("{*}differenceImageResults"):
        sector = int(d.get("sector"))
        if not int(m[1]) <= sector <= int(m[2]) or sector in v["sectors"]:
            raise ValueError("inconsistent sectors")
        if (
            int(d.get("numberOfCadencesInTransit")) <= 0
            or int(d.get("numberOfCadencesOutOfTransit")) <= 0
        ):
            continue
        good = set()
        for p in d.findall("{*}differenceImagePixelData"):
            f = p.find("{*}meanFluxDifference")
            signal, error = float(f.get("value")), float(f.get("uncertainty"))
            if math.isfinite(signal) and math.isfinite(error) and error > 0:
                good.add((int(p.get("ccdRow")), int(p.get("ccdColumn"))))
        if len(good) >= 9:
            v["sectors"].append(sector)
    v["status"] = "multi_sector" if len(v["sectors"]) >= 2 else "insufficient_sectors"
    return v


def main(root, offline):
    os.umask(0o077)
    root = root.resolve()
    if root.is_relative_to(Path(__file__).resolve().parents[3]):
        raise ValueError("store private records outside the checkout")
    history = (root.parent / "history.json").read_bytes()
    held = set(json.loads(history)["ids"])
    if not held:
        raise ValueError("missing previous TESS reservation")
    directory = root / "xml"
    directory.mkdir(parents=True, exist_ok=True)
    lock = (root / ".lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    selection = select(root, offline)
    inventory = root / "inventory.json"
    old = json.loads(inventory.read_bytes()) if inventory.exists() else {"rows": []}
    commitment = sha((root / "selection.json").read_bytes())
    if inventory.exists() and (
        old["selection_sha256"] != commitment or old["history_sha256"] != sha(history)
    ):
        raise ValueError("selection or history changed")
    if offline and len(old["rows"]) != len(selection):
        raise ValueError("incomplete inventory")
    previous = {r["file"]: r for r in old["rows"]}
    known = {r["file"]: r["sha256"] for r in old["rows"] if "sha256" in r}

    def acquire(item):
        name = item["file"]
        path = directory / name
        if item["host"] in held:
            if path.exists():
                raise ValueError("isolate prior observations outside this reserve")
            return {"file": name, "status": "prior_reservation"}
        if offline and not path.exists() and name in previous and name not in known:
            if previous[name]["status"] in (
                "multi_sector",
                "insufficient_sectors",
                "unmatched_event",
                "prior_reservation",
            ):
                raise ValueError("missing observation or incorrect reservation")
            return previous[name]
        try:
            data, info = fetch(
                directory / name,
                PRODUCT + name,
                lambda d: inspect(d, item),
                24_000_000,
                offline,
            )
            return dict(file=name, size=len(data), sha256=sha(data), **info)
        except HTTPError as exc:
            if exc.code in (429, 503):
                time.sleep(45)
            return {"file": name, "status": f"http_{exc.code}"}
        except (OSError, ET.ParseError, ValueError) as exc:
            return {"file": name, "status": type(exc).__name__}

    print("Selected", len(selection), "distinct hosts", flush=True)
    rows = []
    with ThreadPoolExecutor(3) as pool:
        for i in range(0, len(selection), 18):
            for row in pool.map(acquire, selection[i : i + 18]):
                name = row["file"]
                if name in known and row.get("sha256") != known[name]:
                    raise ValueError("cached product changed")
                rows.append(row)
            summary = {
                "planned": len(selection),
                "attempted": len(rows),
                "files": sum("sha256" in x for x in rows),
                "bytes": sum(x.get("size", 0) for x in rows),
                "status": dict(Counter(x["status"] for x in rows)),
            }
            print(summary, flush=True)
            if not offline and len(rows) >= len(old["rows"]):
                write(
                    inventory,
                    {
                        "summary": summary,
                        "rows": rows,
                        "selection_sha256": commitment,
                        "history_sha256": sha(history),
                    },
                )
    if offline and (
        old["rows"] != rows
        or old["summary"] != summary
        or old["selection_sha256"] != sha((root / "selection.json").read_bytes())
    ):
        raise ValueError("inventory mismatch")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    main(args.root, args.offline)
