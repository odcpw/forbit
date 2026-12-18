"""Join complete research snapshots. No changes to records, routing or observations."""

import argparse
import hashlib
import io
import stitched
import csv
import re
import math
from collections import Counter
import json
from pathlib import Path
import sqlite3
import statistics
from astropy.io import fits

from common import DATA, DB, HERE, sha, utc, write_json
from benchmark import tess_reserve
import eclipse_review
import field_check
import sky
import track_review
import vetting


def fading(folder):
    targets = {
        json.loads(line)["id"] for line in (folder / "fading").read_text().splitlines()
    }
    with (folder / "fadevari_classifier_result").open() as f:
        binaries = {
            v["source_id"]
            for v in csv.DictReader(f)
            if v["classifier_best_class_name"] == "ECL"
        }
    with (folder / "fadevari_eclipsing_binary").open() as f:
        periods = {
            v["source_id"]: 1 / float(v["frequency"])
            for v in csv.DictReader(f)
            if v["source_id"] in targets and float(v["frequency"]) > 0
        }
    return dict(total=len(targets), eclipsing=len(targets & binaries), periods=periods)


def nearby_orbits(folder, lead):
    """Keep period disagreements and neighbors. A cone is not a host identification."""
    catalog = folder / "orbits.csv"
    if not catalog.exists():
        return []
    matches = []
    with catalog.open() as f:
        for row in csv.DictReader(f):
            a, d = map(math.radians, [lead["dec"], float(row["dec"])])
            delta = math.radians(float(row["ra"]) - lead["ra"])
            dist = (
                math.sin((a - d) / 2) ** 2
                + math.cos(a) * math.cos(d) * math.sin(delta / 2) ** 2
            )
            sep = 7200 * math.degrees(math.asin(math.sqrt(min(1, dist))))
            if sep < 65:
                matches.append(
                    dict(
                        gaia=row["source_id"],
                        period=float(row["period"]),
                        type=row["solution_type"],
                        arcsec=round(sep, 2),
                    )
                )
    return matches


def motion(folder):
    result = track_review.extensions(read(folder / "alerts.json"))
    for group in result["extensions"]:
        for point in group["additional"]:
            key = point["id"]
            if point["check"] != "pending" or not re.fullmatch(r"ZTF[a-z0-9]+", key):
                continue
            path = folder / key
            if not path.is_file():
                continue
            lines = path.read_text().splitlines()
            if not lines or lines[0].strip() not in ("# Flag: 0", "# Flag: 1"):
                continue
            # Match the station SkyBoT criterion. An empty result cannot clear a track.
            for line in lines:
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.split("|")
                if float(cols[7]) <= max(5, 3 * float(cols[6])):
                    point.update(check="matched", sha256=sha(path))
        if all(v["check"] == "matched" for v in group["additional"]):
            result["counts"]["all_extensions_matched"] += 1
    return result


def read(path):
    return json.loads(path.read_bytes())


def kepler(c, path):
    rows = [json.loads(line) for line in path.open()]
    if (
        not rows
        or len({r["kic"] for r in rows}) != len(rows)
        or any(
            r["total"] != len(rows) or r["started"] != rows[0]["started"] for r in rows
        )
    ):
        raise ValueError("Partial or mixed sweep")
    candidates = []
    for row in rows:
        if row["status"] != "inspect":
            continue
        k = row["kic"]
        fit = row["fit"]
        name = "KIC " + k
        known = c.execute(
            "select period,status from records where name=? and source='kepler'",
            (name,),
        ).fetchall()
        seen = any(
            p
            and abs(fit["period"] / p - 1) < 0.002
            and status in ("Needs review", "Catalog overlap", "Reported target")
            for p, status in known
        )
        path_lc = sky.screen.CACHE / (row["screen"] + ".fits")
        diagnostic = dict(state="incomplete")
        apertures = dict(state="incomplete", blockers=["Missing cached photometry"])
        raw = stitched.read(path_lc) if stitched.available(path_lc) else None
        if raw and hashlib.sha256(raw).hexdigest() == row["sha256"]:
            a = sky.screen.unpack(k, raw)[0]
            b = sky.residual(a, row["known"])
            diagnostic = eclipse_review.check(b, fit)
            diagnostic["subcycles"] = eclipse_review.subcycles(b, fit["period"])
            with fits.open(io.BytesIO(raw)) as h:
                apertures = vetting.assess(
                    h[1].data, fit["period"], fit["hours"], fit["epoch"]
                )
        candidates.append(
            dict(
                name=name,
                screen=row["screen"],
                program=row["program"],
                seen=seen,
                ra=row["ra"],
                dec=row["dec"],
                period=fit["period"],
                early=fit["training"]["depth"],
                late=fit["holdout"]["depth"],
                eclipse=diagnostic,
                apertures=apertures,
            )
        )
    return dict(
        total=len(rows),
        started=rows[0]["started"],
        states=Counter(r["status"] for r in rows),
        programs=Counter(r["program"] for r in rows),
        candidates=candidates,
    )


def fields(folder):
    predictions = read(folder / "predictions")
    results = {r["target"]: r for r in read(folder / "fields")}
    sources = read(folder / "tess.json")
    extras = read(folder / "extra")
    if set(sources) != set(results) or set(extras) != set(predictions):
        raise ValueError("Incomplete TESS snapshot")
    rows = []
    for target, v in predictions.items():
        extra = extras[target]
        original = sources[target]
        if (
            v["digest"] != results[target]["digest"]
            or v["digest"] != original["digest"]
            or str(v["sector"]) in original["files"]
            or extra.get("sha256") in original["files"].values()
        ):
            raise ValueError("Mismatched or reused image")
        depths = [
            x["ppm"]
            for x in results[target]["fits"].values()
            if x["state"] == "measured"
        ]
        data = dict(
            target=target,
            sector=v["sector"],
            period=v["model"][0],
            state="missing",
            orbits=nearby_orbits(folder, v["lead"]),
        )
        if "sha256" in extra:
            measured = field_check.check_extra(v, folder / "raw" / extra["sha256"])
            if any(measured[k] != extra[k] for k in measured):
                raise ValueError("Fixed-window replay mismatch")
            a, b = measured["primary"], measured["secondary"]
            if (
                a["state"] == "measured"
                and len(depths) >= 2
                and statistics.median(depths) > 0
            ):
                ratio = a["ppm"] / statistics.median(depths)
                passed = (
                    a["n"] >= 3
                    and a["positive"] >= 0.75 * a["n"]
                    and 0.5 <= ratio <= 2
                    and a["peak_pixels"] <= 1.5
                )
                data.update(
                    state="repeated" if passed else "inconsistent",
                    n=a["n"],
                    positive=a["positive"],
                    ppm=a["ppm"],
                    half=b.get("ppm"),
                    offset=a["peak_pixels"],
                    sha256=extra["sha256"],
                )
        rows.append(data)
    return dict(total=len(results), rows=rows)


def report(folder):
    paths = (
        "sky.jsonl",
        "alerts.json",
        "fields",
        "tess.json",
        "predictions",
        "extra",
        "reserved.json",
        "joint",
        "fading",
        "fadevari_classifier_result",
        "fadevari_eclipsing_binary",
    )
    panel = read(folder / "reserved.json")
    with sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=10) as c:
        tess_reserve.verify(panel, tess_reserve.exposure(c, DATA), require_full=False)
        kp = kepler(c, folder / "sky.jsonl")
    return dict(
        stamp=utc(),
        kepler=kp,
        tess=fields(folder),
        motion=motion(folder),
        fading=fading(folder),
        enrollment=panel["enrolled"],
        goals=tess_reserve.GOAL,
        eclipses=read(folder / "joint"),
        inputs={
            p: sha(folder / p) for p in (*paths, "orbits.csv") if (folder / p).is_file()
        },
        source={
            p: sha(HERE / p)
            for p in (
                "sky.py",
                "sky_report.py",
                "track_review.py",
                "field_check.py",
                "eclipse_review.py",
                "benchmark/tess_reserve.py",
                "benchmark/eclipse_audit.py",
            )
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    result = report(args.folder)
    destination = DATA / "sky"
    destination.mkdir(exist_ok=True)
    write_json(destination / "latest.json", result)
    print(sha(destination / "latest.json"), result["kepler"]["states"])
