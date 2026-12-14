"""Single-use, balanced KBONUS transfer study. Lock identities before any flux access."""

import fcntl
import hashlib
import json
import sqlite3
import time
import traceback
from collections import Counter

from common import DATA, DB, HERE, atomic_write, fb, sha, utc, write_json

STORE = DATA / "balanced-v2"
REFERENCE = "05f306d8c3e2d9a161810458617c177aef969f0b891b28dc7365adcebe0ed3e5"
GROUPS = ("deep", "long", "outside2", "red")
NOISE, PULSES = 48, 16


def reference():
    prior = json.loads((DATA / "blind-noise-v1/plan.json").read_bytes())
    if fb.identity(prior) != REFERENCE:
        raise ValueError("Expected original sealed forecast")
    return prior["plan"]


def select(c):
    import numpy as np
    from scipy.spatial import cKDTree

    excluded = set(reference()["excluded"])
    excluded.update(json.loads((DATA / "blind-noise-v1/roster.json").read_bytes()))
    panel = (DATA / "panel/manifest").read_text().strip()
    excluded.update(
        str(x["kepid"]) for x in fb.read(DATA / "panel" / (panel + ".json"))["controls"]
    )
    excluded.update(p.stem for p in (DATA / "blind-timing").glob("*.done"))
    # Explicitly exclude the public positive control as well as all prior experiments.
    excluded.add("3342467")
    for table in ("statistics", "trials", "screens", "sealed_test", "dispatch"):
        excluded.update(k for (k,) in c.execute("select kic from " + table))

    def vectors(coords):
        a, b = np.deg2rad(np.asarray(coords)).T
        return np.stack(
            [np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)], axis=-1
        )

    used = [
        (ra, dec)
        for k, ra, dec in c.execute("select kic,ra,dec from stars")
        if k in excluded
    ]
    tree = cKDTree(vectors(used))
    radius = 2 * np.sin(np.deg2rad(36 / 3600) / 2)
    pools = {g: [] for g in GROUPS}
    for k, gaia, bucket, dr, red, mag, ra, dec in c.execute("""
        select s.kic,a.gaia,a.bucket,a.dr,s.red,s.mag,s.ra,s.dec from stars s
        join coverage a using(kic) join jobs j on j.lane='kepler' and j.key=s.kic
        where j.finished is null and j.attempts=0 and s.planets='[]' and a.links='[]'
        and s.quarters>=12 and s.crowd>=.75 and s.psf>=.40 and s.mag>0
        and a.gaia like 'Gaia DR3 %'"""):
        if k in excluded:
            continue
        if dr == "outside" and 17 < mag <= 19:
            group = "red" if red else "outside2"
        elif dr == "complete" and not red and bucket in ("long", "deep") and mag <= 17:
            group = bucket
        else:
            continue
        pools[group].append(
            dict(kic=k, gaia=gaia, bucket=bucket, group=group, mag=mag, ra=ra, dec=dec)
        )

    chosen, ids = [], set()
    for g in reversed(GROUPS):
        pool = sorted(pools[g], key=lambda x: fb.identity(["transfer-v2", x["gaia"]]))
        pool_vectors = vectors([(x["ra"], x["dec"]) for x in pool])
        distances = tree.query(pool_vectors)[0]
        selected = []
        for x, v, d in zip(pool, pool_vectors, distances):
            if (
                d < radius
                or x["gaia"] in ids
                or any(np.linalg.norm(v - u) < radius for u in chosen)
            ):
                continue
            ids.add(x["gaia"])
            chosen.append(v)
            selected.append(x)
            if len(selected) == NOISE + PULSES:
                break
        if len(selected) < NOISE + PULSES:
            raise ValueError(f"Only {len(selected)} independent stars for {g}")
        pools[g] = selected
    return [
        dict(pools[g][i], study="noise" if i < NOISE else "pulses", index=i)
        for i in range(NOISE + PULSES)
        for g in GROUPS
    ]


def roster():
    payload = json.loads((STORE / "roster.json").read_bytes())
    if fb.identity(payload["plan"]) != payload["seal"]:
        raise ValueError("Roster checksum failed")
    return payload


def freeze(commit=False):
    STORE.mkdir(mode=0o700, exist_ok=True)
    with (STORE / "roster.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (STORE / "roster.json").exists():
            raise ValueError("Already reserved. Do not redraw.")
        c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=10)
        c.execute("begin")
        rows = select(c)
        c.close()
        print(Counter((x["study"], x["group"]) for x in rows))
        if commit:
            plan = dict(
                stamp=utc(),
                reference=REFERENCE,
                selector=sha(HERE / "transfer.py"),
                rows=rows,
            )
            seal = fb.identity(plan)
            write_json(STORE / "roster.json", dict(plan=plan, seal=seal))
            print(seal)


class Delivery:
    """Finite, opt-in interleave in the existing download pool. Never refetch a success."""

    def __init__(self):
        self.pending = {}
        self.turn = 0
        if (STORE / "roster.json").exists():
            try:
                rows = roster()["plan"]["rows"]
            except (OSError, KeyError, ValueError):
                traceback.print_exc()
                return
            for row in rows:
                k = row["kic"]
                if not (STORE / (k + ".json")).exists():
                    self.pending[k] = row["bucket"]

    def pick(self, c, excluded):
        self.turn += 1
        if not self.pending or self.turn % 3 == 0:
            return
        now = time.time()
        # The normal rotation keeps its cursor. Survey attribution uses the actual bucket.
        with c:
            c.execute("begin immediate")
            for k, bucket in list(self.pending.items()):
                if k in excluded:
                    continue
                job = c.execute(
                    "select attempts,due,finished from jobs where key=? and lane='kepler'",
                    (k,),
                ).fetchone()
                if not job or job[2] is not None or job[0] >= 3:
                    self.pending.pop(k)
                    continue
                if job[1] > now:
                    continue
                c.execute(
                    """insert or ignore into dispatch select ?,?,?,version
                          from surveys order by rowid desc limit 1""",
                    (k, bucket, utc()),
                )
                return k, job[0]

    def retain(self, k, raw):
        if k not in self.pending:
            return
        try:
            digest = hashlib.sha256(raw).hexdigest()
            atomic_write(STORE / (digest + ".fits"), raw)
            write_json(STORE / (k + ".json"), dict(digest=digest, stamp=utc()))
            self.pending.pop(k)
        except OSError:
            traceback.print_exc()  # A failed study copy must not retry an archive download.


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--freeze", action="store_true")
    freeze(parser.parse_args().freeze)
