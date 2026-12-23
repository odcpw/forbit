"""Construct a disjoint, metadata-only TESS challenge. No photometry imports."""

import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def xyz(rows):
    a, d = np.radians(rows).T
    return np.column_stack([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])


def enroll(w):
    audit = {}

    def read(key, p):
        b = p.read_bytes()
        audit[key] = sha(b)
        return b

    def load(key, p):
        return json.loads(read(key, p))

    def table(key, p):
        return list(csv.DictReader(read(key, p).decode("utf-8-sig").splitlines()))

    priv = w / "coverage24-private"
    h = w / "forward19"
    cat = w / "reserve10/catalogs"
    bench = w / "bench05"
    old = load("prior", h / "prior.json")
    extra = load("exposure", h / "exposure.json")
    previous = (
        load("forward", HERE.parent / "forward/roster.json")["targets"]
        + load("reserve23", HERE.parent / "reserve23/roster.json")["targets"]
    )
    live = load("active", priv / "active.json")
    if len(live) < 16000 or len(previous) != 51:
        raise ValueError("prior inventory")
    sky = cKDTree(
        xyz(
            old["sky"]
            + extra["current"]
            + extra["reserved"]
            + extra["previous"]
            + live
            + load("history", h / "live.json")
            + [[r["ra"], r["dec"]] for r in previous]
        )
    )
    fields = cKDTree(xyz(old["fields"]))
    seen = set(map(int, old["tic"] + extra["ids"])) | {int(r["tic"]) for r in previous}
    seen.update(map(int, read("products", h / "products").split()))
    seen.update(map(int, read("seen", priv / "seen.txt").split()))
    eb = table("eb", cat / "eb.csv")
    counts = Counter(int(v["tess_id"]) for v in eb)
    ps = table("historical", priv / "ps.csv")
    planet_ids = {
        int(v["tic_id"].split()[-1])
        for v in table("ps", cat / "ps.csv") + ps
        if v["tic_id"]
    }
    known = set(counts) | planet_ids
    for key, path, field in [
        ("TOI", cat / "toi.csv", "tid"),
        ("CTOI", w / "reserve11/aux/ctoi.csv", "TIC ID"),
        ("community binary", cat / "live-clean.csv", "tic__tess_id"),
    ]:
        known.update(
            int(v[field]) for v in table(key, path) if v[field].strip().isdigit()
        )
    candidates = {}
    for v in sorted(
        ps,
        key=lambda x: (x["pl_pubdate"], x["pl_refname"], x["pl_name"], x["pl_tranmid"]),
    ):
        ref = re.search(
            r"adsabs.harvard.edu/abs/((?:19|20)\d\d[^/ ]*)/", v["pl_refname"]
        )
        if not (
            ref
            and int(ref[1][:4]) < 2018
            and v["tic_id"]
            and v["pl_tsystemref"] in ("BJD", "BJD-TDB")
        ):
            continue
        k = int(v["tic_id"].split()[-1])
        epoch = float(v["pl_tranmid"]) - 2457000
        if k not in counts and -9000 < epoch < 1120:
            candidates[k] = dict(
                kind="planet",
                epoch=epoch,
                period=float(v["pl_orbper"]),
                hours=float(v["pl_trandur"]),
                name=v["pl_name"],
                ref=ref[1],
                timescale=v["pl_tsystemref"],
            )
    for v in eb:
        k = int(v["tess_id"])
        if (
            counts[k] != 1
            or k in planet_ids
            or not all(v[t] for t in ("period", "prim_width_2g", "bjd0", "sectors"))
        ):
            continue
        if (
            max(map(int, v["sectors"].split(","))) > 39
            or v["date_modified"][:10] > "2021-12-31"
        ):
            continue
        p = float(v["period"])
        candidates[k] = dict(
            kind="binary",
            period=p,
            epoch=float(v["bjd0"]),
            hours=24 * p * float(v["prim_width_2g"]),
            ref=v["sectors"],
        )
    candidates = {
        k: v
        for k, v in candidates.items()
        if k not in seen
        and 0.5 < v["hours"] < 7
        and 5.2 * v["hours"] <= v["period"] * 24
        and v["period"] < 11
    }
    pool = defaultdict(dict)
    chips = {}
    reject = seen | known
    near = defaultdict(list)
    for s in range(1, 97):
        raw = read("list" + str(s), bench / "lists" / f"{s:03}.csv")
        lines = [line for line in raw.splitlines() if line[:1].isdigit()]
        rows = np.array([line.split(b",")[:6] for line in lines], float)
        if not np.isfinite(rows).all() or len(set(rows[:, 0])) != len(rows):
            raise ValueError(("invalid list", s))
        ids = rows[:, 0].astype(int)
        chips[s] = rows
        q = np.where(np.isin(ids, list(candidates)))[0]
        if not len(q):
            continue
        vec = xyz(rows[:, 4:6])
        tree = cKDTree(vec)
        for i in q:
            k = int(ids[i])
            if s < 47 and candidates[k]["kind"] == "binary":
                continue
            pool[k][s] = rows[i].tolist()
            if candidates[k]["kind"] == "binary":
                for j in tree.query_ball_point(vec[i], 120 / 206265):
                    d = np.linalg.norm(vec[i] - vec[j]) * 206265
                    if (
                        d >= 10
                        and ids[j] not in reject
                        and np.all(rows[j, 1:3] == rows[i, 1:3])
                    ):
                        near[k].append((float(d), -s, int(ids[j]), rows[j].tolist()))
    chosen = []
    used = []

    def fresh(r, dist=360):
        v = xyz([r[4:6]])[0]
        return (
            sky.query(v)[0] * 206265 >= 360
            and fields.query(v)[0] * 206265 >= 1440
            and all(np.linalg.norm(x - v) * 206265 >= dist for x in used)
        )

    def mark(r):
        seen.add(int(r[0]))
        used.append(xyz([r[4:6]])[0])

    order = sorted(pool, key=lambda k: sha(f"coverage24/{k}".encode()))

    def unit(r):
        return dict(tic=int(r[0]), ra=r[4], dec=r[5], tmag=r[3])

    for role, cap in [("paired", 24), ("planet", 36), ("binary", 24)]:
        size = 0
        for k in order:
            if size >= cap:
                break
            v = candidates[k]
            seq = sorted(pool[k])
            if (
                k in seen
                or v["kind"] != ("planet" if role == "planet" else "binary")
                or not fresh(pool[k][seq[-1]])
            ):
                continue
            if role == "paired":
                pair = next(
                    (x for x in sorted(near[k]) if x[2] not in seen and fresh(x[3])),
                    None,
                )
                if pair is None:
                    continue
                d, neg, _, other = pair
                seq = [-neg]
            else:
                if len(seq) < 2:
                    continue
                seq = seq[-10:] if len(seq) >= 10 else seq[-3:]
            main = pool[k][seq[-1]]
            row = dict(
                **v,
                **unit(main),
                cohort=role,
                sectors=seq,
                slots=min(8, math.floor(v["period"] / (2.6 * v["hours"] / 24))),
            )
            if role == "paired":
                row.update(neighbour=unit(other), arcsec=round(d, 3))
                mark(other)
            mark(main)
            chosen.append(row)
            size += 1
    print(
        Counter((row["cohort"], len(row["sectors"])) for row in chosen), file=sys.stderr
    )
    # Match a distant comparison by target-list magnitude, not measured flux.
    # Use precisely the same sectors and clock. No selected field gets reused.
    negative = []

    def names(s):
        raw = read("products" + str(s), bench / "products" / f"{s}.txt")
        names = re.findall(
            rb"^curl -C - -L -o (tess[0-9]{13}-s[0-9]{4}-([0-9]{16})-[0-9]{4}-s_lc\.fits) ",
            raw,
            re.M,
        )
        by_id = {int(k): name.decode() for name, k in names}
        if len(names) != len(by_id) or len(names) < 1000:
            raise ValueError(("invalid product list", s))
        return by_id

    files = {s: names(s) for s in sorted({s for r in chosen for s in r["sectors"]})}

    def add(r):
        r["products"] = [files[s][r["tic"]] for s in r["sectors"]]
        return r

    def transfer(r, alt, role):
        return dict(
            alt,
            **{k: r[k] for k in ("period", "hours", "epoch", "slots", "sectors")},
            cohort=role,
            origin=r["tic"],
        )

    pairs = []
    for r in chosen:
        add(r)
        if "neighbour" in r:
            pairs.append(add(transfer(r, r.pop("neighbour"), "near")))
        if r["cohort"] == "paired":
            continue
        seq = r["sectors"]
        k = r["tic"]
        allowed = None
        for s in seq:
            a = chips[s]
            q = pool[k][s]
            ids = {
                int(i)
                for i in a[(a[:, 1] == q[1]) & (a[:, 2] == q[2]), 0]
                if int(i) in files[s]
            }
            allowed = ids if allowed is None else allowed & ids
        latest = chips[seq[-1]]
        cand = latest[np.isin(latest[:, 0], list(allowed - reject - seen))]
        for record in sorted(
            cand.tolist(), key=lambda x: (abs(x[3] - r["tmag"]), x[0])
        ):
            if (
                fresh(record)
                and np.linalg.norm(
                    xyz([record[4:6]])[0] - xyz([[r["ra"], r["dec"]]])[0]
                )
                * 206265
                >= 1800
            ):
                mark(record)
                negative.append(add(transfer(r, unit(record), "distant")))
                break
        else:
            print("No control", k, file=sys.stderr)
    rows = chosen + pairs + negative
    print(len(rows), sum(len(x["sectors"]) for x in rows), file=sys.stderr)
    return dict(rows=rows, metadata=audit)


if __name__ == "__main__":
    print(
        json.dumps(enroll(Path(sys.argv[1])), allow_nan=False, sort_keys=True, indent=1)
    )
