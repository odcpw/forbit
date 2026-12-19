"""Watch a finite run of future TESS releases. Never rerank or contact observers."""

import argparse
import csv
import datetime as dt
import json
import os
from pathlib import Path
import re
import sys
from urllib.error import HTTPError
from urllib.request import urlopen

from astropy import constants, units as u
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.time import Time

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "station")]
import transits as tr
import diagnostic
from spoc import INDEX, load, require, retrieve, sha
from archive_space import archive_has_room

START, STOP = 112, 125
FIRST_LIST = "2b1d71c573959891648a5b1b8f6e1e1027c509294a7cdee482ca7f5b8e32f7b1"


def forecasts():
    path = HERE / "forecasts.json"
    token = tr.digest(path)
    require(
        token + " transit-forecasts"
        in (HERE / "seals.sha256").read_text().splitlines(),
        "forecast not sealed",
    )
    doc = load(path)
    roster = HERE / "roster.json"
    require(doc["roster"] == tr.digest(roster), "changed roster")
    data = {}
    for target, estimate in zip(load(roster)["targets"], doc["rows"], strict=True):
        key = target["tic"]
        require(key == estimate["tic"] and key not in data, "target mismatch")
        data[key] = (target, estimate["clock"])
    return token, data


def geocentric(row, btjd):
    """BJD_TDB to approximate Earth-centre reception UTC with geometric light time."""
    bary = Time(btjd + 2457000, format="jd", scale="tdb")
    direction = SkyCoord(row["ra"] * u.deg, row["dec"] * u.deg).cartesian.xyz.value
    reception = bary
    for _ in range(3):
        position = get_body_barycentric("earth", reception, ephemeris="builtin").xyz
        reception = bary - (position @ direction / constants.c).to(u.s)
    return reception.utc.isot[:19] + "Z"


def calendar(path):
    require(tr.digest(path) == FIRST_LIST, "changed sector 112 target list")
    with path.open() as f:
        targets = {
            int(r["TICID"])
            for r in csv.DictReader(l for l in f if not l.startswith("#"))
        }
    _, data = forecasts()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "planet",
            "tic",
            "cycle_from_box",
            "approx_geocentric_utc",
            "linear_half90_min",
            *[name + "_bjd_tdb" for name in tr.METHODS],
        ]
    )
    for key, (row, early) in data.items():
        if key not in targets or not early:
            continue
        start, end = 4396.5, 4422.5
        p = row["period"]
        anchor = early["box"]["epoch"]
        for n in range(int((start - anchor) / p) - 1, int((end - anchor) / p) + 2):
            predictions = []
            width = ""
            for name in tr.METHODS:
                model = early[name]
                cycle = n - round((model["epoch"] - anchor) / p)
                t = model["epoch"] + cycle * model["period"]
                predictions.append(round(t + 2457000, 8))
                if "cov" in model:
                    width = round(tr.interval(model, cycle), 3)
            if start <= t < end:
                out.writerow(
                    [row["planet"], key, n, geocentric(row, t), width, *predictions]
                )


def published(sector):
    try:
        with urlopen(INDEX + f"tesscurl_sector_{sector}_lc.sh", timeout=45) as r:
            raw = r.read(10_000_001)
            require(
                len(raw) == int(r.headers["Content-Length"]) <= 10_000_000,
                "listing size",
            )
    except HTTPError as exc:
        if exc.code == 404:
            return None
        raise
    # Parse the published script as data only. Never execute it.
    require(raw.startswith(b"#!/bin/sh"), "unexpected listing")
    pattern = (
        rf"^curl -C - -L -o (tess\d{{13}}-s{sector:04d}-(\d{{16}})-\d{{4}}-s_lc\.fits) "
    )
    pairs = re.findall(pattern, raw.decode(), re.M)
    files = {int(k): f for f, k in pairs}
    require(
        len(files)
        == len(pairs)
        == sum(l.startswith(b"curl ") for l in raw.splitlines())
        and len(files) > 4000,
        "incomplete or duplicate products",
    )
    return sha(raw), files


def save(path, value):
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")
    os.replace(tmp, path)


def check(root):
    token, data = forecasts()
    folder = root / "station" / "forward19"
    (folder / "fits").mkdir(exist_ok=True, parents=True)
    used = {}

    def complete():
        # The entire original panel remains the denominator. No repeated
        # interim tests while the release stream is still arriving.
        endpoint = folder / "final.json"
        panel = [used.get(k, dict(tic=k, measured=[])) for k in data]
        result = (
            tr.summarize(panel) if any(len(r["measured"]) >= 2 for r in panel) else None
        )
        value = dict(
            forecast_sha256=token,
            hosts=len(panel),
            observed=len(used),
            descriptive_only=list(diagnostic.comparison(panel)),
            result=result,
            promoted=False,
        )
        if endpoint.exists():
            require(load(endpoint) == value, "changed follow-up summary")
        else:
            save(endpoint, value)
        return f"Follow-up complete, {len(used)} of {len(data)} hosts with products"

    for s in range(START, STOP + 1):
        path = folder / f"s{s:04}.json"
        if path.exists():
            prior = load(path)
            require(
                prior["forecast_sha256"] == token and prior["sector"] == s,
                "changed run",
            )
            for r in prior["rows"]:
                require(r["tic"] not in used and r["tic"] in data, "bad receipt")
                require(
                    tr.digest(folder / "fits" / r["product"]) == r["sha256"],
                    "product drift",
                )
                used[r["tic"]] = r
            continue
        if len(used) == len(data):
            return complete()
        if dt.date.today() < dt.date(2027, 1, 17):
            return f"Waiting for sector {s} to finish"
        if not archive_has_room(root, bulk=True):
            return "Paused by the station storage reserve"
        release = published(s)
        if not release:
            return f"Waiting for sector {s} archive release"
        stamp, files = release
        rows = []
        for key, (row, early) in data.items():
            if key not in files or key in used:
                continue
            if not archive_has_room(root, bulk=True):
                return "Paused by the station storage reserve"
            name = files[key]
            digest = retrieve((folder, (s, f"{key:016d}", name)))
            require(digest, "unavailable product")
            visit = tr.native_flux(folder / "fits" / name, s, key)
            if visit is not None:
                require(visit[0][0] > 4395, "not a future visit")
            events = (
                tr.measure(visit, row, early) if early and visit is not None else []
            )
            rows.append(dict(tic=key, product=name, sha256=digest, measured=events))
        save(
            path,
            dict(
                sector=s,
                forecast_sha256=token,
                manifest_sha256=stamp,
                rows=rows,
                promoted=False,
            ),
        )
        return f"Scored sector {s}, {len(rows)} first visits"
    return complete()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("calendar", "check"))
    p.add_argument("path", type=Path)
    a = p.parse_args()
    if a.action == "calendar":
        calendar(a.path)
    else:
        print(check(a.path))
