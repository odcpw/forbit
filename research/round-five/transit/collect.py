"""Acquire spatially separated public CoRoT backgrounds. No injections or scores."""

import argparse
import fcntl
import hashlib
import json
import os
import re
import secrets
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
OLD = ("IRa01", "LRa01", "LRa02", "LRc01", "LRc02", "LRc03")
RUNS = ("LRa03", "LRa04", "LRa05", "LRc04", "LRc05", "LRc07", "LRc08")
PER_RUN = 64
NASA = "https://exoplanetarchive.ipac.caltech.edu"
BASE = NASA + "/data/ETSS/corot_exo"
CONE = 180
TABLE = "https://exoplanetarchive.ipac.caltech.edu/applications/ETSS/docs/corot_exo_{}_wget_part1.bat"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def save(path, data):
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(data, sort_keys=True, allow_nan=False, indent=1) + "\n")
    tmp.replace(path)


def fetch(path, url, cap, offline=False):
    if path.exists():
        b = path.read_bytes()
        if not (0 < len(b) <= cap):
            raise ValueError("invalid cache size")
        return b
    if offline:
        raise ValueError("missing cached metadata")
    for attempt in range(3):
        time.sleep((0.35, 2, 6)[attempt])
        try:
            with urlopen(
                Request(url, headers={"User-Agent": "fOrbit CoRoT reserve research"}),
                timeout=22,
            ) as stream:
                body = stream.read(cap + 1)
                if not (
                    0 < len(body) <= cap
                    and len(body)
                    == int(stream.headers.get("Content-Length", len(body)))
                ):
                    raise ValueError("incomplete or oversized response")
                if path.suffix == ".fits" and (
                    not body.startswith(b"SIMPLE  ") or len(body) % 2880
                ):
                    raise ValueError("invalid FITS response")
                if path.suffix == ".txt" and b"wget -O EN2_STAR_MON_" not in body:
                    raise ValueError("invalid file list")
                if path.suffix == ".tbl" and b"corotid|" not in body:
                    raise ValueError("invalid table")
            tmp = path.with_suffix(".partial")
            tmp.write_bytes(body)
            tmp.replace(path)
            return body
        except HTTPError as exc:
            if exc.code in (404, 429, 503) or attempt == 2:
                raise
        except (OSError, ValueError):
            if attempt == 2:
                raise


def vector(ra, dec):
    a, d = np.radians([ra, dec])
    if not 0 <= ra < 360 or not -90 <= dec <= 90:
        raise ValueError("invalid position")
    return np.array([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])


def metadata(root, offline):
    hashes, old, boxes, candidates = {}, set(), [], {}
    md = root / "metadata"
    for run in OLD + RUNS:
        raw = fetch(
            md / (run + ".tbl"), f"{BASE}/dataset/{run}/{run}.tbl", 10_000_000, offline
        )
        hashes[run + ".tbl"] = sha(raw)
        rows = raw.decode().splitlines()
        header = next(x for x in rows if x.startswith("|"))
        names = [x.strip() for x in header.split("|")[1:-1]]
        cuts = [m.start() for m in re.finditer(r"\|", header)]

        spans = {name: slice(cuts[i], cuts[i + 1]) for i, name in enumerate(names)}
        selected = {
            k: spans[k]
            for k in (
                "corotid",
                "run_code",
                "alpha",
                "delta",
                "exptime",
                "startdat",
                "end_date",
            )
        }
        positions = []
        if run in RUNS:
            listing = fetch(md / (run + ".txt"), TABLE.format(run), 3_000_000, offline)
            hashes[run + ".txt"] = sha(listing)
            files = re.findall(
                r"^wget -O (EN2_STAR_MON_[0-9]{10}_[0-9T]+_[0-9T]+\.fits) ",
                listing.decode(),
                re.MULTILINE,
            )
            by_id = {int(f.split("_")[3]): f for f in files}
            if not files or len(by_id) != len(files):
                raise ValueError("invalid list")
            candidates[run] = []
        for row in rows:
            if not row.strip() or row.startswith(("|", "\\")):
                continue
            values = {k: row[s].strip() for k, s in selected.items()}
            uid = int(values["corotid"])
            if values["run_code"] != run:
                raise ValueError("run mismatch")
            ra, dec = float(values["alpha"]), float(values["delta"])
            vector(ra, dec)
            if run in OLD:
                old.add(uid)
                positions.append((ra, dec))
            elif (
                uid in by_id
                and values["exptime"] == "512.000"
                and float(values["end_date"]) - float(values["startdat"]) >= 75
            ):
                candidates[run].append(
                    {"run": run, "uid": uid, "file": by_id[uid], "ra": ra, "dec": dec}
                )
        if run in OLD:
            if len(positions) < 5000:
                raise ValueError("short prior table")
            boxes.append((np.min(positions, 0) - 0.06, np.max(positions, 0) + 0.06))
    for label in ("three", "four"):
        src = HERE.parents[1] / f"round-{label}/blind/sources.json"
        hashes[label] = sha(src.read_bytes())
        if any(
            int(v["file"].split("_")[3]) not in old
            for v in json.loads(src.read_bytes())
        ):
            raise ValueError("incomplete prior exclusions")
    return hashes, old, boxes, candidates


def select(root, salt, offline):
    hashes, used, boxes, options = metadata(root, offline)
    vecs, chosen = [], []
    for run in RUNS:
        options[run].sort(key=lambda r: sha((salt + r["file"]).encode()), reverse=True)
    for _ in range(PER_RUN):
        for run in RUNS:
            while options[run]:
                row = options[run].pop()
                point = np.array([row["ra"], row["dec"]])
                if row["uid"] in used or any(
                    np.all(lo <= point) and np.all(point <= hi) for lo, hi in boxes
                ):
                    continue
                v = vector(*point)
                if vecs and np.any(
                    np.array(vecs) @ v >= np.cos(np.radians((CONE + 3) / 3600))
                ):
                    continue
                vecs.append(v)
                chosen.append(row)
                used.add(row["uid"])
                break
            else:
                raise ValueError("insufficient distinct positions")
    return {"salt": salt, "sources": hashes, "rows": chosen}


def acquire(root, row):
    name = row["file"]
    try:
        b = fetch(
            root / "fits" / name,
            BASE + "/FITSfiles/" + row["run"] + "/" + name,
            5_000_000,
        )
        return dict(**row, sha256=sha(b), size=len(b))
    except (OSError, ValueError) as exc:
        return dict(**row, error=getattr(exc, "code", type(exc).__name__))


def coverage(root, row):
    """Apply the existing extraction test. Do not expose fluxes or signal outcomes."""
    if "error" in row:
        return dict(**row, status="unavailable")
    path = root / "fits" / row["file"]
    body = path.read_bytes()
    if sha(body) != row["sha256"] or len(body) != row["size"]:
        raise ValueError("FITS fingerprint changed")
    with fits.open(path, memmap=False) as doc:
        # Older releases can use non-standard NaN cards for ancillary
        # magnitudes. Never read or repair them. Check the science table
        # strictly and validate the required primary metadata separately.
        if len(doc) != 2 or not isinstance(doc[1], fits.BinTableHDU):
            raise ValueError("unexpected CoRoT product")
        doc[1].verify("exception")
        h = doc[0].header
        if any(hdu.verify_checksum() == 0 or hdu.verify_datasum() == 0 for hdu in doc):
            raise ValueError("FITS checksum mismatch")
        if (
            int(h["COROTID"]) != row["uid"]
            or h["RUN_CODE"] != row["run"]
            or float(h["EXPTIME"]) != 512
        ):
            raise ValueError("FITS metadata mismatch")
        sky = vector(float(h["ALPHA"]), float(h["DELTA"]))
        if sky @ vector(row["ra"], row["dec"]) < np.cos(np.radians(1 / 3600)):
            raise ValueError("FITS coordinates differ from catalog")
    from population import extract

    series = extract(path)
    if series is None:
        return dict(**row, status="insufficient_sampling")
    t = series[0]
    return dict(
        **row, status="eligible", triples=len(t), span_days=round(float(np.ptp(t)), 6)
    )


def inventory(root, plan, receipts):
    if len(receipts) != len(plan["rows"]):
        raise ValueError("incomplete transfer ledger")
    vecs = []
    records = []
    for original, row in zip(plan["rows"], receipts, strict=True):
        if any(row[k] != v for k, v in original.items()):
            raise ValueError("transfer ledger out of order")
        records.append(coverage(root, row))
        vecs.append(vector(original["ra"], original["dec"]))
    vecs = np.array(vecs)
    similarity = vecs @ vecs.T
    np.fill_diagonal(similarity, -1)
    minimum = float(np.degrees(np.arccos(similarity.max())) * 3600)
    if minimum <= CONE + 2:
        raise ValueError("insufficient angular separation")
    valid = [r for r in records if r["status"] == "eligible"]
    summary = {
        "requested": len(records),
        "eligible": len(valid),
        "status_counts": dict(Counter(r["status"] for r in records)),
        "eligible_by_run": dict(Counter(r["run"] for r in valid)),
        "fits_bytes": sum(r.get("size", 0) for r in records),
        "min_catalog_separation_arcsec": round(minimum, 3),
        "labels_generated": False,
        "production_eligible": False,
    }
    return {
        "summary": summary,
        "rows": records,
        "roster_sha256": sha((root / "selection.json").read_bytes()),
    }


def main(root, check):
    sys.path.insert(0, str(HERE.parents[1] / "round-three/blind"))
    os.umask(0o077)
    if root.is_relative_to(HERE.parents[2]):
        raise ValueError("store the reserve outside the checkout")
    root.mkdir(parents=True, exist_ok=True)
    lock = (root / ".lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    for d in ["metadata", "fits"]:
        (root / d).mkdir(exist_ok=True)
    plan = root / "selection.json"
    target = root / "inventory.json"
    ledger = root / "receipts.json"
    if check and not (target.exists() and plan.exists() and ledger.exists()):
        raise ValueError("no complete inventory to verify")
    if (target.exists() and not ledger.exists()) or (
        ledger.exists() and not plan.exists()
    ):
        raise ValueError("missing selection or transfer ledger")
    previous = json.loads(plan.read_bytes()) if plan.exists() else None
    data = select(
        root,
        previous["salt"] if previous else secrets.token_hex(32),
        check or target.exists(),
    )
    if previous is None:
        save(plan, data)
    elif previous != data:
        raise ValueError("roster changed")
    if ledger.exists():
        result = inventory(root, data, json.loads(ledger.read_bytes()))
        if target.exists():
            if json.loads(target.read_bytes()) != result:
                raise ValueError("inventory changed")
        else:
            save(target, result)
        print(json.dumps(result["summary"], sort_keys=True))
        return
    print("Selected", len(data["rows"]), flush=True)
    receipts = []
    with ThreadPoolExecutor(4) as pool:
        for i in range(0, len(data["rows"]), 16):
            batch = list(
                pool.map(lambda row: acquire(root, row), data["rows"][i : i + 16])
            )
            receipts.extend(batch)
            if any(x.get("error") in (429, 503) for x in batch):
                raise RuntimeError("archive throttled, resume later")
            print(
                "Attempted",
                len(receipts),
                "failed",
                sum("error" in x for x in receipts),
                flush=True,
            )
    save(ledger, receipts)
    result = inventory(root, data, receipts)
    save(target, result)
    print(json.dumps(result["summary"], sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Revalidate the complete private cache offline",
    )
    args = parser.parse_args()
    main(args.root.resolve(), args.check)
