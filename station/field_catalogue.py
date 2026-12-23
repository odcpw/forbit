"""Local field checks on frozen survey releases, including non-unique aliases."""

from collections import Counter
from datetime import datetime
from functools import lru_cache
import csv
import hashlib
import io
import json
import math
import time

import numpy as np
from scipy.spatial import cKDTree
from common import DATA, fb
from archive import pointer
import survey
from shortlist import CTOI, WEEK, community_rows

BINARY = "https://archive.stsci.edu/hlsps/tess-ebs/hlsp_tess-ebs_tess_lcf-ffi_s0001-s0026_tess_v1.0_cat.csv"
EB_SHA = "97e81f6c01716a431379ab6bd37d1182b611a485107110e0eba830f817ba7a8f"
TABLES = ("koi", "tce", "toi", "planet", "eb")


def validate_binary(blob):
    if hashlib.sha256(blob).hexdigest() != EB_SHA:
        raise ValueError("MAST TESS-EBs v1.0 changed")


def prepare(fetch):
    fetch([], BINARY, validate=validate_binary)
    fetch([], CTOI, WEEK, validate=community_rows)


def supplemental(blob, binary):
    if binary:
        validate_binary(blob)
        rows = list(csv.DictReader(io.StringIO(blob.decode("utf-8-sig"))))
        if len(rows) != 4584:
            raise ValueError("Sparse catalogue")
    else:
        rows = community_rows(blob)
    for r in rows:
        if None in r or None in r.values():
            raise ValueError("Malformed catalogue row")
        if binary:
            tic, p, x, y = (r[k] for k in ("tess_id", "period", "ra", "dec"))
            label = f"TIC {tic}.{r['signal_id']}"
        else:
            tic, p, x, y, label = (
                r[k] for k in ("TIC ID", "Period (days)", "RA", "Dec", "CTOI")
            )
        if not tic.isdigit() or not label.strip():
            raise ValueError("Invalid catalogue identity")
        yield (
            (float(x), float(y)),
            dict(
                source="tess_eb_1_26" if binary else "ctoi",
                label=label,
                tic=tic,
                period=survey.num(p),
            ),
            None,
        )


def receipt(url):
    ref = json.loads(pointer(url).read_bytes())
    if ref["url"] != url:
        raise ValueError("Catalogue URL mismatch")
    return ref


@lru_cache(maxsize=1)
def index(version, ctoi, eb):
    meta = fb.read(DATA / (version + ".json"))
    inputs = {name: meta["inputs"][name] for name in TABLES}
    paths = fb.files(dict(inputs, ctoi={"sha256": ctoi}, binary={"sha256": eb}))
    entries, _, counts = survey.catalog(inputs)
    if any(meta["counts"][k] != counts[k] for k in TABLES):
        raise ValueError("Survey totals changed")
    for name in ("ctoi", "binary"):
        entries.extend(supplemental(paths[name].read_bytes(), name == "binary"))
    if not all(0 <= ra < 360 and -90 <= dec <= 90 for (ra, dec), _, _ in entries):
        raise ValueError("Invalid catalogue position")
    tree = cKDTree(survey.vec([pos for pos, _, _ in entries]))
    return tree, entries, meta["stamp"]


def ratio(period, prior):
    if not prior or not math.isfinite(prior) or prior <= 0:
        return None
    for k in range(1, 9):
        for r in (k, 1 / k):
            if abs(period / prior / r - 1) < 0.002:
                return r
    return None


def match(tree, entries, lead, radius):
    ra, dec, p = (float(lead[k]) for k in ("ra", "dec", "period"))
    if not (0 <= ra < 360 and -90 <= dec <= 90 and math.isfinite(p) and p > 0):
        raise ValueError("Invalid lead")
    center = survey.vec([(ra, dec)])[0]
    idx = tree.query_ball_point(center, 2 * math.sin(math.radians(radius / 3600) / 2))
    matches = []
    for j in idx:
        _, ref, host = entries[j]
        sep = 7200 * math.degrees(math.asin(np.linalg.norm(tree.data[j] - center) / 2))
        matches.append(
            dict(ref, kic=host, arcsec=round(sep, 3), ratio=ratio(p, ref["period"]))
        )
    return sorted(matches, key=lambda m: (m["arcsec"], m["source"], m["label"]))


def check(c, lead, radius=90):
    # No download or inferred identification. A nearby star can host a different signal.
    try:
        row = c.execute(
            "select version from surveys order by rowid desc limit 1"
        ).fetchone()
        if not row:
            raise ValueError("No coverage release")
        community, binary = receipt(CTOI), receipt(BINARY)
        version = row[0]
        tree, entries, stamp = index(version, community["sha256"], binary["sha256"])
        for when, age in [(stamp, 9 * 86400), (community["accessed"], WEEK)]:
            if not 0 <= time.time() - datetime.fromisoformat(when).timestamp() < age:
                raise ValueError("Catalogue refresh overdue")
        matches = match(tree, entries, lead, radius)
        return dict(
            complete=True,
            survey=version,
            ctoi=community["sha256"],
            tess_eb=EB_SHA,
            radius_arcsec=radius,
            matches=matches,
            novelty="unresolved",
        )
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        return dict(complete=False, error=str(exc)[:130], novelty="unresolved")


def hold(result):
    if not result.get("complete"):
        return "Local catalogue check missing or stale"
    if any(r["ratio"] for r in result["matches"]):
        return "Nearby catalogue period or harmonic"
    return None


def audit(c):
    totals = {}
    for lane in ("TESS", "Kepler"):
        groups = Counter()
        for state, key in c.execute(
            "select state,digest from lab_result where lane=?", (lane,)
        ):
            d = fb.read(DATA / "lab" / (key + ".json"))
            e = d["evidence"]
            if lane == "Kepler":
                star = fb.read(fb.resolve(e["run"]))["result"]
                lead = dict(ra=e["ra"], dec=e["dec"], period=star["period"])
            else:
                lead = e["lead"]
            result = check(c, lead, 60 if lane == "Kepler" else 90)
            groups["total"] += 1
            if not result["complete"]:
                groups["incomplete"] += 1
                groups["reason " + result["error"]] += 1
                continue
            hits = result["matches"]
            groups["near"] += int(bool(hits))
            groups["period"] += int(bool(hold(result)))
            if state == "review":
                groups["review"] += 1
                groups["review_period"] += int(bool(hold(result)))
            groups.update({x["source"] for x in hits if x["ratio"]})
        totals[lane] = dict(groups)
    return totals


if __name__ == "__main__":
    import sqlite3, sys
    from contextlib import closing

    if sys.argv[1:] == ["prepare"]:
        from lab import fetch
        from archive_space import archive_has_room

        if not archive_has_room(DATA.parent, bulk=True):
            raise SystemExit("Storage hold")
        prepare(fetch)
    with closing(
        sqlite3.connect((DATA / "index.db").as_uri() + "?mode=ro", uri=True)
    ) as c:
        print(json.dumps(audit(c), sort_keys=True))
