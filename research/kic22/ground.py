"""Evaluate a Kepler-only clock on resolved Palomar ZTF r-band exposures."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

HERE = Path(__file__).resolve().parent
CLOCK = json.loads((HERE / "ztf-clock.json").read_bytes())
OIDS = {
    "728205200029788": "east",
    "1727214100046229": "east",
    "728205200029820": "target",
    "1727214100046247": "target",
}
SOURCE = SkyCoord(298.17243525, 39.92456056, unit="deg")
PALOMAR = EarthLocation.from_geodetic(-116.86, 33.36, 1700)
iers.conf.auto_download = False


def series(data):
    values = {"target": {}, "east": {}}
    quality = int(CLOCK["quality"])
    for key, name in OIDS.items():
        rows = [x for x in data if x["oid"] == key and int(x["catflags"]) == quality]
        if not rows or any(x["filtercode"] != CLOCK["band"] for x in rows):
            raise ValueError("missing object or unexpected filter")
        med = np.median([float(x["mag"]) for x in rows])
        for r in rows:
            exp = r["expid"]
            mag, error = float(r["mag"]) - med, float(r["magerr"])
            if exp in values[name] or not np.isfinite(mag + error) or error <= 0:
                raise ValueError("ambiguous or invalid photometry")
            values[name][exp] = float(r["mjd"]), mag, error
    pairs = {}
    for exp in sorted(set(values["target"]) & set(values["east"])):
        t, m1, s1 = values["target"][exp]
        u, m2, s2 = values["east"][exp]
        if u != t:
            raise ValueError("exposure time disagreement")
        pairs[exp] = (u, m2 - m1, float(np.hypot(s1, s2)))
    values["east_minus_target"] = pairs
    return values


def compare(rows):
    mjd, mags, errors = np.array(list(rows.values())).T
    utc = Time(mjd, format="mjd", scale="utc", location=PALOMAR)
    t = (utc.tdb + utc.light_travel_time(SOURCE)).jd - 2454833
    p = CLOCK["period"]
    dx = (t - CLOCK["epoch"] + p / 2) % p - p / 2
    central = abs(dx) <= CLOCK["width"] / 2
    outer = (abs(dx) >= 0.10) & (abs(dx) <= 0.40)
    result = {
        "total": len(t),
        "in_dip": int(central.sum()),
        "comparison": int(outer.sum()),
        "nights_in_dip": int(len(np.unique(np.floor(mjd[central])))),
    }
    if min(central.sum(), outer.sum()) < 2:
        return result
    result["change_mag"] = round(float(mags[central].mean() - mags[outer].mean()), 5)
    result["median_change_mag"] = round(
        float(np.median(mags[central]) - np.median(mags[outer])), 5
    )
    # Cadences in one intensive follow-up run share systematics. Show each UTC
    # date and the sensitivity to excluding the most sampled date.
    dates = utc.isot[:].astype(str)
    dates = np.array([d[:10] for d in dates])

    def by_date(use):
        return {
            day: dict(
                n=int((use & (dates == day)).sum()),
                mean=round(float(np.mean(mags[use & (dates == day)])), 5),
            )
            for day in np.unique(dates[use])
        }

    hit = by_date(central)
    reference = by_date(outer)
    result["days"] = hit
    result["comparison_nights"] = len(reference)
    result["equal_date_change"] = round(
        float(
            np.mean([d["mean"] for d in hit.values()])
            - np.mean([d["mean"] for d in reference.values()])
        ),
        5,
    )
    busiest = max(hit, key=lambda k: hit[k]["n"])
    remaining = dates != busiest
    if (central & remaining).any() and (outer & remaining).any():
        result["excluding_busiest_date"] = round(
            float(mags[central & remaining].mean() - mags[outer & remaining].mean()), 5
        )
    result["busiest_date"] = busiest
    result["binned"] = []
    for start in range(-120, 120, 10):
        use = (dates == busiest) & (dx * 1440 >= start) & (dx * 1440 < start + 10)
        if use.sum() >= 2:
            result["binned"].append(
                dict(
                    mid_min=start + 5,
                    count=int(use.sum()),
                    relative_mag=round(float(mags[use].mean()), 5),
                    nominal_error=round(
                        float(np.linalg.norm(errors[use]) / use.sum()), 5
                    ),
                )
            )
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--download", action="store_true")
    args = p.parse_args()
    path = args.folder / "reds.csv"
    if args.download and not path.exists():
        args.folder.mkdir(parents=True, exist_ok=True)
        with urlopen(CLOCK["query"], timeout=210) as r:
            raw = r.read(3_000_000)
        if hashlib.sha256(raw).hexdigest() != CLOCK["sha256"]:
            raise ValueError("archive response changed")
        with path.open("xb") as f:
            f.write(raw)
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != CLOCK["sha256"]:
        raise ValueError("expected original photometry")
    with path.open() as f:
        curves = series(list(csv.DictReader(f)))
    print(
        json.dumps(
            {k: compare(v) for k, v in curves.items()},
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
