"""Coverage-conditioned long-period controls. No data from the candidate queue."""

from collections import defaultdict
import hashlib
from pathlib import Path

import numpy as np

from common import DATA, HERE, fb, sha, write_json

ROOT = DATA / "lab" / "windows"
METHOD = sha(Path(__file__))


def opportunities(t):
    """At 48 periods and 32 phases, count well sampled 4.8 h events with local baseline."""
    t = np.asarray(t, float)
    if len(t) < 2 or not np.isfinite(t).all() or np.any(np.diff(t) < 0):
        raise ValueError("Invalid coverage times")
    p = np.geomspace(60, 300, 48)[:, None, None]
    phase = (np.arange(32) + 0.5) / 32
    cycles = np.arange(1 + int(np.ptp(t) / 60))[:, None]
    centers = t[0] + p * (phase + cycles)
    take = centers <= t[-1]
    x = centers[take]
    a, b, c, d, e, f = np.searchsorted(
        t, x + np.array([-0.50, -0.17, -0.10, 0.10, 0.17, 0.50])[:, None]
    )
    take[take.copy()] = (b - a >= 2) & (d - c >= 4) & (f - e >= 2)
    return int(np.sum(take.sum(axis=1) >= 3))


def coverage(record, cache):
    from screen import unpack

    result = record["result"]
    source = result["input"]
    key = dict(
        kic=result["kic"],
        fits=source,
        method=METHOD,
        engine=fb.identity(record["source"]),
    )
    digest = fb.identity(key)
    if digest in cache:
        return cache[digest]
    raw = (DATA / "null-search" / (source + ".fits")).read_bytes()
    if hashlib.sha256(raw).hexdigest() != source:
        raise ValueError("Coverage input mismatch")
    a = unpack(result["kic"], raw)[0]
    from transit import PARAMS

    count = opportunities(a[0, a[4] <= PARAMS["last_training_quarter"]])
    cache[digest] = count
    return count


def rank_check(train, test):
    """Each draw index contributes one score per star. Ties count against rejection."""
    n = len(train)
    rank = (n + 1) // 100
    if n < 100 or len(test) < 40:
        return None
    cut = np.partition(train, n - rank, axis=0)[n - rank]
    rates = (test > cut).mean(axis=1)
    rng = np.random.default_rng(39817)
    interval = np.quantile(
        rng.choice(rates, (2000, len(rates))).mean(axis=1), [0.025, 0.975]
    )
    return dict(
        expected=rank / (n + 1),
        observed=float(rates.mean()),
        interval=interval.tolist(),
        contributors=int((rates > 0).sum()),
        cutoff=fb.identity(cut.tolist()),
    )


def compare(cohort, stars, anchor):
    fit = [v for v in stars if not v["held"] and v["id"] in anchor]
    if len(fit) < 200:
        return []
    median = np.median([v["windows"] for v in fit])
    rows = []
    for sparse in (True, False):

        def member(v):
            return (v["windows"] < median) == sparse

        group = [v for v in fit if member(v)]
        for future in (False, True):
            test = [
                v
                for v in stars
                if v["held"] and member(v) and (v["id"] not in anchor) == future
            ]
            row = dict(
                cohort=cohort,
                sparse=sparse,
                future=future,
                training=len(group),
                held=len(test),
                split=float(median / 1536),
                families=[],
            )
            rows.append(row)
            if len(group) < 100 or len(test) < 40:
                continue
            for family, name in enumerate(("shift", "block")):

                def scores(items):
                    return np.array([v["maxima"][:, family] for v in items])

                observed = scores(test)
                row["families"].append(
                    dict(
                        family=name,
                        pooled=rank_check(scores(fit), observed),
                        matched=rank_check(scores(group), observed),
                    )
                )
    return rows


def study(records, version):
    """Freeze each first eligible cohort. Never score a later holdout against a moving fit."""
    import json

    folder = ROOT / version / METHOD
    folder.mkdir(parents=True, exist_ok=True)
    cache_file = folder / "coverage.json"
    cache = json.loads(cache_file.read_bytes()) if cache_file.exists() else {}
    groups = defaultdict(list)
    ids = set()
    for record in records:
        if fb.identity(record["source"]) != version or record["source"]["draws"] != 64:
            raise ValueError("Control version mismatch")
        k = record["result"]["kic"]
        if k in ids or record["held"] != (
            int(fb.identity(["hold-v1", k])[:8], 16) % 4 == 0
        ):
            raise ValueError("Unverified control split")
        ids.add(k)
        groups[record["cohort"]].append(record)
    rows, anchors = [], {}
    for cohort, group in groups.items():
        if (
            sum(not v["held"] for v in group) < 200
            or sum(v["held"] for v in group) < 80
        ):
            continue
        if any(
            sha(path) != group[0]["source"]["files"][path.name]
            for path in (
                HERE / "screen.py",
                HERE / "gpu.py",
                HERE.parent / "engine/transit.py",
            )
        ):
            raise ValueError("Preprocessing changed")
        ptr = folder / (fb.identity(cohort) + ".anchor")
        hashes = {v["result"]["kic"]: fb.identity(v) for v in group}
        if not ptr.exists():
            from common import atomic_write

            key = fb.identity(hashes)
            write_json(folder / (key + ".json"), hashes)
            atomic_write(ptr, key.encode())
        key = ptr.read_text().strip()
        anchor = fb.read(folder / (key + ".json"))
        if not anchor.items() <= hashes.items():
            raise ValueError("Frozen cohort changed")
        anchors[cohort] = key
        stars = []
        for v in group:
            if not v["held"] and v["result"]["kic"] not in anchor:
                continue
            m = np.array(v["result"]["maxima"])
            if m.shape != (64, 2, 2) or not np.isfinite(m).all():
                raise ValueError("Invalid null maxima")
            stars.append(
                dict(
                    id=v["result"]["kic"],
                    held=v["held"],
                    windows=coverage(v, cache),
                    maxima=m[:, :, 1],
                )
            )
            if len(stars) % 50 == 0:
                write_json(cache_file, cache)
        write_json(cache_file, cache)
        rows.extend(compare(cohort, stars, anchor))
    return dict(method=METHOD, anchors=anchors, rows=rows)
