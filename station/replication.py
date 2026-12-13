"""Single-use external photometry commitments for private follow-up only."""

import argparse
import csv
import hashlib
import json
import os
import re
from datetime import datetime
from pathlib import Path

import numpy as np
from astropy.time import Time
from scipy.stats import binom

from common import DATA, HERE, RAW, atomic_write, connect, fb, sha, utc, write_json
import transit


def init(c):
    c.execute("""create table if not exists sealed_test(
        number integer primary key autoincrement, kic text unique, plan text unique,
        raw text unique, commitment text unique, result text unique)""")


def policy():
    return {
        name: sha(HERE / name)
        for name in ("replication.py", "evidence.py", "../engine/transit.py")
    }


def register(c, plan_id, description):
    if not re.fullmatch("[a-f0-9]{64}", plan_id):
        raise ValueError("Invalid prediction")
    plan = fb.read(DATA / (plan_id + ".json"))
    k = str(plan["kic"])
    latest = c.execute(
        "select id from predictions where kic=? order by stamp desc limit 1", (k,)
    ).fetchone()
    if (
        not latest
        or latest[0] != plan_id
        or not plan.get("covariance")
        or not plan["fit"].get("fit")
    ):
        raise ValueError("Need current fitted prediction and timing covariance")
    for field in (
        "instrument",
        "archive_reference",
        "custodian",
        "localization_evidence",
        "independence_evidence",
    ):
        if (
            not isinstance(description.get(field), str)
            or not description[field].strip()
        ):
            raise ValueError("Missing " + field)
    if (
        description.get("mode") not in ("post-registration ground", "withheld archive")
        or description.get("unseen_complete_series") is not True
        or description.get("independent_nights") is not True
        or str(description.get("kic")) != k
        or re.search("kepler|tess|kbonus", description["instrument"], re.I)
    ):
        raise ValueError(
            "Require independent, host-resolved photometry withheld from this search"
        )
    digest = description["sha256"]
    if not re.fullmatch("[a-f0-9]{64}", digest) or (RAW / digest).exists():
        raise ValueError("Require an unused SHA-256 supplied before unblinding")
    with c:
        c.execute("begin immediate")
        n = c.execute("select coalesce(max(number),0)+1 from sealed_test").fetchone()[0]
        doc = dict(
            number=n,
            plan=plan_id,
            description=description,
            created=utc(),
            policy=policy(),
        )
        key = fb.identity(doc)
        write_json(DATA / (key + ".json"), doc)
        c.execute(
            "insert into sealed_test values(?,?,?,?,?,null)",
            (n, k, plan_id, digest, key),
        )
    return key


def evaluate(raw, plan, mode, number):
    from evidence import sigma

    reader = csv.DictReader(raw.decode().splitlines())
    if reader.fieldnames != ["bjd_tdb", "relative_flux", "sigma"]:
        raise ValueError("Require photometry in BJD_TDB, relative flux and uncertainty")
    arr = np.asarray([[float(r[k]) for k in reader.fieldnames] for r in reader])
    if len(arr) < 50 or not np.isfinite(arr).all():
        raise ValueError("Invalid photometry")
    t, y, e = arr.T
    if (
        min(e) <= 0
        or min(y) <= 0
        or not 0.9 < np.median(y) < 1.1
        or min(t) < 2400000
        or max(t) > Time.now().tdb.jd + 0.01
        or np.any(np.diff(t) <= 0)
    ):
        raise ValueError(
            "Require chronological observations, positive uncertainties and normalized flux"
        )
    after = Time(datetime.fromisoformat(plan["created"])).tdb.jd + 0.01
    if mode == "post-registration ground" and t[0] <= after:
        raise ValueError("Predates registration")
    if mode == "withheld archive" and t[-1] >= after - 0.01:
        raise ValueError("Not a withheld archival series")
    fit = plan["fit"]
    period, duration = fit["period"], fit["hours"] / 24
    if (
        not 0.1 < period < 10000
        or not 0 < duration < period * 0.15
        or not fit["depth_ppm"] > 0
    ):
        raise ValueError("Invalid plan")
    t = t - 2454833
    events = transit.events(
        np.array([t, y, e, y, np.zeros_like(t)]), period, duration, fit["epoch"]
    )
    # Coverage-only selection, before examining the sign. One non-overlapping
    # event per 24 hours or longer. Keep every eligible night, including misses.
    rows = []
    for row in events:
        center = row["bkjd"]
        sd = sigma(fit, plan["covariance"], row["cycle"])
        if sd is None or not 0 <= 3 * sd <= fit["hours"] * 20 or row["points"] < 5:
            continue
        if rows and center - rows[-1]["bkjd"] < max(1, 5 * duration):
            continue
        # Require baseline on both sides and reject isolated points across long gaps.
        dt = t - center
        if any(
            np.count_nonzero((dt * s > 0.85 * duration) & (dt * s < 2.5 * duration)) < 5
            for s in (-1, 1)
        ):
            continue
        if any(
            np.count_nonzero((dt * s > 0) & (dt * s < 0.5 * duration)) < 2
            for s in (-1, 1)
        ):
            continue
        if row["depth_ppm"] is None or not row["error_ppm"] > 0:
            raise ValueError("Nonpositive error or invalid depth")
        rows.append(row)
    stats = transit.estimate(rows)
    n = len(rows)
    hits = sum(v["depth_ppm"] > 0 for v in rows)
    # Under independent nights and Pr(positive | null) <= 1/2. The series
    # must be selected before unblinding. Sum of all allocated alpha <= 0.01.
    p = float(binom.sf(hits - 1, n, 0.5))
    alpha = 0.01 / (number * (number + 1))
    expected = fit["depth_ppm"]
    passed = (
        n >= 10
        and p <= alpha
        and stats["snr"] >= 8
        and abs(stats["depth"] - expected) <= min(3 * stats["error"], 0.2 * expected)
        and max(abs(v["depth_ppm"] - expected) / v["error_ppm"] for v in rows) < 5
    )
    return dict(
        mode=mode,
        n=n,
        positive=hits,
        sign_tail=p,
        budget=alpha,
        passed=bool(passed),
        test=stats,
        events=rows,
        assumptions="Independent, unbiased nightly signs, complete series, localized source. Requires independent human verification.",
    )


def reveal(c, key, path):
    if path.stat().st_size > 64 * 1024**2:
        raise ValueError("CSV too large")
    row = c.execute(
        "select plan,raw from sealed_test where commitment=? and result is null", (key,)
    ).fetchone()
    if not row:
        raise ValueError("Unknown or used commitment")
    lock = fb.read(DATA / (key + ".json"))
    raw = path.read_bytes()
    plan = fb.read(DATA / (row[0] + ".json"))
    if (
        hashlib.sha256(raw).hexdigest() != row[1]
        or lock["policy"] != policy()
        or lock["description"]["sha256"] != row[1]
    ):
        raise ValueError("Changed protocol or input")
    result = evaluate(raw, plan, lock["description"]["mode"], lock["number"])
    doc = dict(commitment=key, result=result, stamp=utc())
    digest = fb.identity(doc)
    with c:
        c.execute("begin immediate")
        if (
            c.execute(
                "update sealed_test set result=? where commitment=? and result is null",
                (digest, key),
            ).rowcount
            != 1
        ):
            raise ValueError("Already scored")
        atomic_write(RAW / row[1], raw)
        write_json(DATA / (digest + ".json"), doc)
    return digest


def current(c, plan, verify=False):
    row = c.execute(
        "select number,raw,commitment,result,plan from sealed_test where kic=(select kic from predictions where id=?)",
        (plan,),
    ).fetchone()
    if not row:
        return None
    number, raw, key, digest, registered = row
    held = dict(
        passed=False, commitment=key, reason="Pending or changed independent evidence"
    )
    if not digest:
        return held
    original = fb.read(DATA / (registered + ".json"))
    if registered != plan:
        latest = fb.read(DATA / (plan + ".json"))
        if any(latest[k] != original[k] for k in ("key", "fit", "covariance", "gaia")):
            return held
    lock = fb.read(DATA / (key + ".json"))
    doc = fb.read(DATA / (digest + ".json"))
    if (
        lock["policy"] != policy()
        or lock["plan"] != registered
        or lock["number"] != number
        or doc["commitment"] != key
        or lock["description"]["sha256"] != raw
    ):
        return held
    if verify:
        if (
            sha(RAW / raw) != raw
            or evaluate(
                (RAW / raw).read_bytes(), original, lock["description"]["mode"], number
            )
            != doc["result"]
        ):
            raise ValueError("Independent replication changed")
    return dict(
        digest=digest,
        commitment=key,
        registration=registered,
        input=raw,
        **doc["result"],
    )


if __name__ == "__main__":
    os.umask(0o077)
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["lock", "reveal"])
    cli.add_argument("digest")
    cli.add_argument("file", type=Path)
    args = cli.parse_args()
    c = connect()
    init(c)
    if args.action == "lock":
        print(register(c, args.digest, json.loads(args.file.read_text())))
    else:
        print(reveal(c, args.digest, args.file))
