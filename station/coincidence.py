"""Kepler ephemeris coincidences. Diagnostics only, never assign a parent or veto a star."""

import json
import math
import sqlite3
import time

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

from common import DATA, DB, HERE, fb, sha, utc, write_json

# BKJD limits are for this Kepler search only. Do not mix missions or clocks.
FIRST, LAST = 131.0, 1590.0
RATIOS = ((1, 1), (2, 1), (3, 1), (4, 1), (3, 2))


def alignment(a, b):
    """Bound cumulative timing error over the mission, including rational aliases."""
    if a["kic"] == b["kic"]:
        return
    short, long = sorted((a, b), key=lambda r: r["period"])
    p, q = short["period"], long["period"]
    # Half the narrower event, allowing one long cadence for sampling.
    tol = min(0.1 * p, 0.02044 + min(a["hours"], b["hours"]) / 48)
    for m, n in RATIOS:
        if abs(m * p - n * q) > 0.002 * n * q:
            continue
        for branch in range(n):
            start = long["epoch"] + branch * q
            first = math.ceil((FIRST - start) / (q * n))
            last = math.floor((LAST - start) / (q * n))
            if last - first < 2:
                continue
            t = start + first * q * n
            offset = math.remainder(t - short["epoch"], p)
            end = offset + (last - first) * (n * q - m * p)
            worst = max(abs(offset), abs(end))
            if worst <= tol:
                return dict(
                    ratio=f"{m}:{n}",
                    minutes=round(worst * 1440, 1),
                    tolerance=round(tol * 1440, 1),
                    predicted=last - first + 1,
                )


def measured(a, b, tolerance):
    # BKJD is a predicted window center. Count only windows having real data
    # on both stars. Correlated depths may also be caused by shared systematics.
    pairs = []
    right = sorted(
        (v["bkjd"], v["depth_ppm"]) for v in b if v.get("depth_ppm") is not None
    )
    if not right:
        return
    times = np.array([t for t, _ in right])
    used = set()
    for v in a:
        if v.get("depth_ppm") is None:
            continue
        i = int(np.abs(times - v["bkjd"]).argmin())
        if i not in used and abs(times[i] - v["bkjd"]) <= tolerance:
            pairs.append((v["depth_ppm"], right[i][1]))
            used.add(i)
    rho = None
    if len(pairs) >= 8 and min(np.ptp(pairs, axis=0)) > 0:
        rho = round(float(spearmanr(*zip(*pairs)).statistic), 3)
    return dict(
        windows=len(pairs), both_dimmer=sum(x > 0 and y > 0 for x, y in pairs), rho=rho
    )


def signals(c):
    retained = {}
    for (
        k,
        key,
        raw,
        review,
        ra,
        dec,
    ) in c.execute("""select s.kic,s.id,s.doc,r.review,r.ra,r.dec
       from statistics s join records r using(id) where r.source='kepler' order by r.review,s.stamp"""):
        row = json.loads(raw)
        retained[k] = dict(
            kic=k,
            id=key,
            kind="refit",
            review=bool(review),
            ra=ra,
            dec=dec,
            period=row["period"],
            hours=row["hours"],
            epoch=row["epoch"],
        )
    yield from retained.values()
    # Read only peaks with support on both sides of the existing time split.
    for k, key, raw in c.execute("""select kic,id,doc from screens where
      (json_extract(doc,'$.result.training.snr')>=5 and json_extract(doc,'$.result.holdout.snr')>=3)
      or (json_extract(doc,'$.result.extended.training.snr')>=5 and json_extract(doc,'$.result.extended.holdout.snr')>=3)"""):
        doc = json.loads(raw)
        if fb.identity(doc) != key:
            raise ValueError("Kepler screen hash mismatch")
        r = doc["result"]
        for kind, peak in (("screen", r), ("extended", r.get("extended"))):
            if (
                not peak
                or (peak["training"]["snr"] or 0) < 5
                or (peak["holdout"]["snr"] or 0) < 3
            ):
                continue
            if (
                k in retained
                and abs(peak["period"] / retained[k]["period"] - 1) < 0.002
            ):
                continue
            yield dict(
                kic=k,
                id=key,
                kind=kind,
                review=False,
                ra=r["ra"],
                dec=r["dec"],
                period=peak["period"],
                hours=peak["hours"],
                epoch=peak["epoch"],
            )


def scan(c):
    rows = list(signals(c))
    matches = []
    if rows:
        lon, lat = np.radians([(r["ra"], r["dec"]) for r in rows]).T
        xyz = np.column_stack(
            [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
        )
        pairs = cKDTree(xyz).query_pairs(
            2 * math.sin(math.radians(0.5)), output_type="ndarray"
        )
        for i, j in pairs:
            a, b = rows[i], rows[j]
            check = alignment(a, b)
            if not check:
                continue
            distance = (
                math.degrees(2 * math.asin(np.linalg.norm(xyz[i] - xyz[j]) / 2)) * 3600
            )
            if a["kind"] == b["kind"] == "refit":
                events = [
                    fb.read(fb.resolve(r["id"]))["result"]["events"] for r in (a, b)
                ]
                check["measured"] = measured(*events, check["tolerance"] / 1440)
            matches.append(dict(a=a, b=b, arcsec=round(distance, 1), **check))
    matches.sort(
        key=lambda pair: (-sum(pair[k]["review"] for k in ("a", "b")), pair["arcsec"])
    )
    keys = sorted({m[k]["kic"] for m in matches for k in ("a", "b") if m[k]["review"]})
    return dict(
        stamp=utc(),
        source=sha(HERE / "coincidence.py"),
        input=fb.identity(rows),
        signals=len(rows),
        hosts=len({r["kic"] for r in rows}),
        review=keys,
        matches=matches,
        promoted=False,
    )


if __name__ == "__main__":
    c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=10)
    while True:
        result = scan(c)
        write_json(DATA / "coincidence.json", result)
        print(result["hosts"], "hosts", len(result["matches"]), "pairs", flush=True)
        time.sleep(1200)
