"""A known incoming arc, an unseen future field, and a missing-point control."""

import csv
import io
import json
from collections import Counter
from pathlib import Path
import sys
import time
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from urllib.error import HTTPError

import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.time import Time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "dec23"))
import arcs
from sample import c

TAP = "https://gea.esac.esa.int/tap-server/tap/sync?"
ARC = arcs.orbit.ARC
NAMES = ["rectilinear", "gravity"]


def encode(x):
    return (json.dumps(x, allow_nan=False, sort_keys=True) + "\n").encode()


def sealed(folder, key):
    locks = dict(
        (k, v)
        for v, k in (
            line.split() for line in (HERE / "seals.sha256").read_text().splitlines()
        )
    )
    raw = (folder / (key + ".json")).read_bytes()
    if c.digest(raw) != locks[key]:
        raise ValueError("changed " + key)
    return json.loads(raw)


def freeze(folder, key, rows):
    b = encode(rows)
    c.save(folder / (key + ".json"), b)
    print(c.digest(b), key, len(rows), flush=True)


def angular(p, q):
    return (
        2
        * ARC
        * np.arcsin(np.minimum(1, 0.5 * np.linalg.norm(np.asarray(q) - p, axis=-1)))
    )


def query(models):
    # Extra room in the query for motion before filtering to 30 arcsec
    # at the observing epoch. Very fast stars can still be missed.
    terms = []
    for v in models:
        if v is not None:
            a, d = np.degrees(np.arctan2(v[1], v[0])) % 360, np.degrees(np.arcsin(v[2]))
            terms.append(
                f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a:.9f},{d:.9f},0.025))"
            )
    if not terms:
        return None
    sql = (
        "SELECT TOP 5000 source_id,ra,dec,pmra,pmdec,ref_epoch FROM gaiadr3.gaia_source WHERE "
        + " OR ".join(terms)
    )
    return TAP + urlencode(
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql)
    )


def parse(b):
    reader = csv.DictReader(io.StringIO(b.decode("utf-8-sig")))
    if reader.fieldnames != ["source_id", "ra", "dec", "pmra", "pmdec", "ref_epoch"]:
        raise ValueError("schema")
    data = list(reader)
    if len(data) >= 5000 or len(set(x["source_id"] for x in data)) != len(data):
        raise ValueError("incomplete cone")
    for r in data:
        if (
            None in r
            or None in r.values()
            or not r["source_id"].isdigit()
            or float(r["ref_epoch"]) != 2016.0
        ):
            raise ValueError("row")
        if not (0 <= float(r["ra"]) < 360 and -90 <= float(r["dec"]) <= 90):
            raise ValueError("coordinates")
        if not np.isfinite([float(r[k] or 0) for k in ["pmra", "pmdec"]]).all():
            raise ValueError("motion")
    return data


def catalogue(folder, rows):
    for i, (_, _, models) in enumerate(rows):
        url = query(models)
        if url is None:
            continue
        dest = folder / (c.digest(url.encode()) + ".csv")
        if dest.exists():
            parse(dest.read_bytes())
            continue
        time.sleep(1.6)
        try:
            with urlopen(
                Request(url, headers={"User-Agent": "fOrbit/0.2 astronomy research"}),
                timeout=40,
            ) as f:
                b = f.read(1048577)
                if len(b) > 1048576:
                    raise ValueError("size")
            parse(b)
            c.save(dest, b)
            print(i + 1, flush=True)
        except HTTPError as ex:
            print("unavailable", i + 1, ex.code, flush=True)
            if ex.code in (403, 429, 503):
                raise
        except (ValueError, OSError) as ex:
            print("failed", i + 1, type(ex).__name__, flush=True)


def neighbours(b, epoch, models):
    rows = parse(b)
    if not rows:
        return np.empty((0, 3))

    def col(key):
        return np.array([float(x[key] or 0) for x in rows])

    pos = SkyCoord(col("ra"), col("dec"), unit="deg")
    dt = Time(epoch, format="mjd", scale="utc").jyear - 2016
    vec = pos.spherical_offsets_by(
        col("pmra") * dt * u.mas, col("pmdec") * dt * u.mas
    ).cartesian.xyz.value.T
    return vec[np.any([angular(p, vec) <= 30 for p in models if p is not None], axis=0)]


def choose(p, field):
    # Anonymous unit vectors only. No identity, order hints or photometry.
    if p is None or not len(field):
        return None
    distances = angular(p, field)
    best = int(np.argmin(distances))
    if distances[best] > 2 or np.count_nonzero(distances == distances[best]) != 1:
        return None
    return best


def matches(folder, cases, forecasts):
    rows = []
    truth = []
    for (key, train, last), (h, epoch, models) in zip(cases, forecasts, strict=True):
        if (key, last[0]) != (h, epoch):
            raise ValueError("identity")
        url = query(models)
        path = folder / (c.digest(url.encode()) + ".csv") if url else None
        if path and not path.is_file():
            rows.append(dict(id=key, missing=True))
            truth.append(None)
            continue
        b = path.read_bytes() if path else b""
        others = neighbours(b, epoch, models) if b else np.empty((0, 3))
        target = arcs.direction([last[1:]])[0]
        candidates = np.vstack((others, target))
        # Stable random ordering independent of proximity to either forecast.
        order = np.random.default_rng(int(key[:16], 16)).permutation(len(candidates))
        which = int(np.flatnonzero(order == len(others))[0])
        decisions = [
            [choose(p, field) for p in models] for field in [candidates[order], others]
        ]
        rows.append(
            dict(
                id=key,
                background=len(others),
                gaia=c.digest(b) if b else None,
                picks=decisions,
                failed=[a is None for a in models],
            )
        )
        truth.append(which)
    return rows, truth


def summary(rows):
    totals = {
        name: Counter(correct=0, wrong=0, silent=0, absent_wrong=0, failed=0)
        for name in NAMES
    }
    paired = Counter()
    for r in rows:
        if r.get("missing"):
            continue
        for name, outcome, absent, failed in zip(
            NAMES, r["outcomes"], r["absent"], r["failed"], strict=True
        ):
            totals[name][outcome] += 1
            totals[name]["absent_wrong"] += int(absent)
            totals[name]["failed"] += int(failed)
        paired["/".join(r["outcomes"])] += 1
    return dict(
        selected=len(rows),
        unavailable=sum(bool(r.get("missing")) for r in rows),
        distractors=sum(r.get("background", 0) for r in rows),
        nonempty_fields=sum(r.get("background", 0) > 0 for r in rows),
        totals=totals,
        paired=paired,
        promoted=False,
    )


def main(cmd, *args):
    if cmd == "recount":
        doc = json.loads((HERE / "results.json").read_bytes())
        if summary(doc["rows"]) != doc["summary"]:
            raise ValueError("count mismatch")
        print(json.dumps(doc["summary"], indent=2))
        return
    prior, folder = map(Path, args)
    if cmd == "catalogue":
        catalogue(folder, sealed(folder, "forecasts"))
        return
    cases = arcs.data(prior, folder, start=224)
    if cmd == "predict":
        freeze(
            folder,
            "forecasts",
            [(k, test[0], arcs.forecast(train, test[0])) for k, train, test in cases],
        )
        return
    forecast = sealed(folder, "forecasts")
    rows, truth = matches(folder, cases, forecast)
    if cmd == "link":
        freeze(folder, "links", rows)
        return
    if cmd != "score" or sealed(folder, "links") != rows:
        raise ValueError("unsealed")
    public = []
    for r, j in zip(rows, truth, strict=True):
        if j is None:
            public.append(dict(missing=True))
            continue
        present, absent = r["picks"]
        outcomes = [
            "silent" if k is None else "correct" if k == j else "wrong" for k in present
        ]
        public.append(
            dict(
                background=r["background"],
                outcomes=outcomes,
                absent=[k is not None for k in absent],
                failed=r["failed"],
            )
        )
    print(
        json.dumps(dict(summary=summary(public), rows=public), indent=2, sort_keys=True)
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
