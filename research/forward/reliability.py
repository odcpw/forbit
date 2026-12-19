"""Check frozen K+T probabilities on fresh injections into separate K-only backgrounds."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import io
import json
import math
import os
from pathlib import Path
import secrets
import stat
import sys

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent / "physical"),
    str(HERE.parents[1] / "station"),
    str(HERE.parents[1] / "engine"),
]
import run as prior
import evaluate

pop, detect, calibration = prior.pop, prior.detect, prior.calibration
require = pop.require
N = 4096
ARMS = ("K", "K_physics")


def ids(db, sql):
    return {str(r[0]) for r in db.execute(sql)}


def excluded(station):
    with pop.store.snapshot(station / "joint/measurements.sqlite") as db:
        held = ids(db, "select kic from measurements")
        require(len(held) == 942, "development archive changed")
    with pop.store.snapshot(station / "reservoir/analysis.sqlite") as db:
        held |= ids(db, "select k from blind")
    with pop.store.snapshot(station / "reservoir/comparison.sqlite") as db:
        held |= ids(db, "select k from hosts")
    with pop.store.snapshot(station / "index.db") as db:
        held |= ids(
            db,
            """select kic from sealed_test union select kic from predictions
                       union select kic from watchlist union select kic from visits
                       union select key from jobs where lane='confirm' and finished is null""",
        )
    return held


def roster(root):
    station = root / "station"
    held = excluded(station)
    files = set()
    for f in (station / "shortlist").iterdir():
        if f.suffix in (".k1", ".fits"):
            try:
                st = f.lstat()
            except FileNotFoundError:
                continue
            if stat.S_ISREG(st.st_mode) and st.st_nlink == 1:
                files.add(f.stem)
    with pop.store.snapshot(station / "reservoir/analysis.sqlite") as db:
        measured = ids(db, "select k from measured where mission='kepler'")
    with pop.store.snapshot(station / "index.db") as db:
        sky = {str(k): (a, d) for k, a, d in db.execute("select kic,ra,dec from stars")}
        pool = {
            str(k): sid
            for k, sid in db.execute(
                "select kic,id from screens where not promoted or audit"
            )
            if sid in files and str(k) in sky and str(k) not in held
        }

        def xyz(keys):
            a, d = np.radians([sky[k] for k in keys if k in sky]).T
            return np.c_[np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)]

        tree = cKDTree(xyz(pool))
        cut = 2 * math.sin(math.radians(1 / 60) / 2)
        keep = (tree.query(tree.data, 2)[0][:, 1] > cut) & (
            cKDTree(xyz(held)).query(tree.data)[0] > cut
        )
        isolated = [k for k, yes in zip(pool, keep, strict=True) if yes]
        isolated.sort(key=lambda k: prior.digest(b"k-only-19/" + k.encode()))
        rows = []
        for k in isolated[:N]:
            sid = pool[k]
            digest, size, audit = db.execute(
                """select json_extract(doc,'$.inputs.curve.sha256'),
                                    json_extract(doc,'$.inputs.curve.bytes'),audit
                                    from screens where id=? and kic=?""",
                (sid, k),
            ).fetchone()
            rows.append([k, sid, digest, size, bool(audit), k in measured])
    return dict(pool=len(pool), isolated=len(isolated), rows=rows)


def checked(data):
    obj = json.loads(data, object_pairs_hook=pop.base.distinct)
    rows = obj["rows"]
    require(
        len(rows) == N and all(len({r[j] for r in rows}) == N for j in (0, 1, 2)),
        "incomplete or repeated background",
    )
    for k, sid, h, n, *_ in rows:
        require(
            k.isdecimal()
            and all(len(v) == 64 and len(bytes.fromhex(v)) == 32 for v in (sid, h))
            and 0 < n <= 5100480,
            "bad input identity",
        )
    return obj


def background(root, row):
    import stitched
    import transit

    k, sid, h, n, *_ = row
    path = root / "station/shortlist" / (sid + ".fits")
    try:
        raw = stitched.read(path)
    except FileNotFoundError:
        return "rotated"
    require(len(raw) == n and prior.digest(raw) == h, "changed input")
    with transit.fits.open(io.BytesIO(raw), memmap=False) as hdus:
        a, b = hdus[0], hdus[1]
        require(
            a.header["HLSPID"] == "KBONUS-BKG"
            and a.header["KEPLERID"] == int(k)
            and b.name == "LIGHTCURVE_STITCHED"
            and a.verify_checksum() == b.verify_checksum() == b.verify_datasum() == 1,
            "wrong or corrupt curve",
        )
        data = b.data
        if all(
            c.bscale is None
            and c.bzero is None
            and c.null is None
            and str(c.format)[-1] in "DEJKI"
            for c in b.columns
        ):
            data = np.asarray(data)
        arr = transit.series(data, "observed")
    if arr.shape[1] < 300:
        return "sparse"
    a = pop.store.measured([arr])
    blocks = np.floor((a[0] - a[0, 0]) / 7)
    unique = np.unique(blocks)
    ids = unique[np.linspace(0, len(unique) - 1, min(22, len(unique)), dtype=int)]
    t, y, e, g = a[:, np.isin(blocks, ids)]
    if len(t) < 300 or np.ptp(t) < 365 or len(np.unique(g)) < 4:
        return "sparse"
    return ("K", t, y, e, g.astype(np.int32), None, None)


def rank(first, bank):
    options = detect.clocks.compare([first], bank)[0]
    solo, _ = detect.rivals.decide(first, None, options)
    if solo[0] is None:
        return None
    require(solo[0] == options[0]["period"], "changed proposal")
    return [
        solo[0],
        detect.pair(solo[0], detect.selective.rank(options[0]["fit"]))[1],
        solo[1],
    ]


def one(task):
    root, seed, i, row = task
    name, bank, truth, a, key = pop.draw(seed, i)
    k = background(root, row)
    if isinstance(k, str):
        return name, k
    sigma = max(np.median(k[3]), 1.4826 * np.median(abs(k[2] - np.median(k[2]))))
    depth = min(
        0.035, a["sn"] * sigma / math.sqrt(len(k[1]) * truth["width"] / truth["period"])
    )
    first = pop.inject(k, truth, a, depth, pop.base.rng(key, i, "extraK"))
    return name, rank(first, bank)


def queues(rows, model):
    require(len(rows) == len(pop.base.distinct(rows)) == N, "incomplete cohort")
    for start in range(0, N, 4):
        block = rows[start : start + 4]
        if any(isinstance(r, str) for _, r in block):
            yield {"status": "incomplete"}
            continue
        offered = [(name, r) for name, r in block if r]
        if not offered:
            yield {"status": "empty"}
            continue
        result = {"status": "filled"}
        for j, arm in enumerate(ARMS, 1):
            name, r = min(offered, key=lambda pair: (-pair[1][j], pair[0]))
            result[arm] = [name, r[0], r[j]]
        result["probability"] = float(
            calibration.predict(model, [result["K_physics"][2]])[0]
        )
        yield result


def predict(root, seed, obj, workers, model):
    require(
        not {r[0] for r in obj["rows"]} & excluded(root / "station"),
        "reservation changed",
    )
    with ProcessPoolExecutor(workers) as pool:
        rows = list(
            pool.map(
                one,
                ((root, seed, i, r) for i, r in enumerate(obj["rows"])),
                chunksize=4,
            )
        )
    return dict(hosts=rows, queues=list(queues(rows, model)))


def conditional(model, x, y):
    """Given each queue's bin, allow independent but unequal injection risks."""
    result = calibration.evaluate(model, x, y)
    # Four bin means and two gains share the 5% error budget. Replace the iid
    # intervals and remove the old gates, which would answer a different question.
    result.pop("pass")
    result.pop("gates")
    factor = math.sqrt(math.log(2 * (len(result["bins"]) + 2) / 0.05) / 2)
    for b in result["bins"]:
        n = b["filled"]
        z = factor / math.sqrt(n) if n else 1
        m = b["observed"] or 0
        b["simultaneous_95"] = [max(0, m - z), min(1, m + z)]
    if y:
        p = calibration.predict(model, x)
        c = model["reference"]
        widths = {
            "brier": 2 * (p - c),
            "log_loss": np.log(p / (1 - p)) - math.log(c / (1 - c)),
        }
        for name, w in widths.items():
            d = result[name]["gain"]
            radius = float(factor * np.linalg.norm(w) / len(y))
            result[name].pop("gain_interval_95")
            result[name]["gain_simultaneous_95"] = [d - radius, d + radius]
    return result


def report(seed, obj, model, forecast):
    rows = forecast["hosts"]
    require(forecast["queues"] == list(queues(rows, model)), "changed review")
    truth, missing = {}, Counter()
    for i, (name, r) in enumerate(rows):
        expected, bank, label, *_ = pop.draw(seed, i)
        require(name == expected, "wrong draw")
        truth[name] = label
        if isinstance(r, str):
            require(r in ("rotated", "sparse"), "unknown omission")
            missing[r] += 1
        elif r is not None:
            require(
                len(r) == 3
                and any(
                    math.isclose(r[0], v * (1 + d / 1400), rel_tol=1e-13)
                    for v in bank
                    for d in detect.clocks.DRIFTS
                )
                and np.isfinite(r).all(),
                "invalid prediction",
            )
    totals = {
        a: Counter(
            dict.fromkeys(
                [
                    "correct",
                    "controls",
                    "wrong_period",
                    "false_reviews",
                    "faint_correct",
                ],
                0,
            )
        )
        for a in ARMS
    }
    paired = {a: [] for a in ARMS}
    x, y = [], []
    for q in forecast["queues"]:
        if q["status"] != "filled":
            continue
        for a in ARMS:
            key, p, s = q[a]
            label = truth[key]
            ok = bool(pop.base.score(label, p))
            paired[a].append((key, ok))
            c = totals[a]
            if ok:
                c["correct"] += 1
                c["faint_correct"] += int(label["faint"])
            else:
                c["false_reviews"] += 1
                c["wrong_period" if label["kind"] == "target" else "controls"] += 1
            if a == "K_physics":
                x.append(s)
                y.append(int(ok))
    metadata = (
        {}
        if obj is None
        else dict(
            audit=sum(r[4] for r in obj["rows"]),
            already_measured=sum(r[5] for r in obj["rows"]),
            pool=obj["pool"],
            isolated=obj["isolated"],
        )
    )
    return dict(
        **metadata,
        study="K-only transfer of frozen K+T map, descriptive only",
        hosts=N,
        missing=missing,
        queues=Counter(q["status"] for q in forecast["queues"]),
        totals=totals,
        paired_filled=evaluate.paired(paired["K_physics"], paired["K"]),
        calibration=conditional(model, x, y),
        promoted=False,
    )


def recount():
    """Public replay starts at committed predictions. No private roster required."""
    locks = {
        tag: h
        for h, tag in (
            s.split() for s in (HERE / "seals.sha256").read_text().splitlines()
        )
    }
    seed = bytes.fromhex((HERE / "retired-reliability.hex").read_text())
    hosts = json.loads((HERE / "anonymous.json").read_bytes())
    model = prior.calibrated()
    forecast = dict(hosts=hosts, queues=list(queues(hosts, model)))
    require(
        prior.digest(seed) == locks["reliability-seed"]
        and prior.digest(prior.encode(forecast)) == locks["reliability-forecasts"],
        "changed inputs",
    )
    result = report(pop.base.key(seed, 0, "konly-reliability19"), None, model, forecast)
    expected = json.loads((HERE / "reliability.json").read_bytes())
    for name in ("audit", "already_measured", "pool", "isolated"):
        del expected[name]
    require(prior.encode(result) == prior.encode(expected), "different public scores")
    print("Reproduced the sealed decisions, scores and calibration statistics.")


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action", choices=("roster", "prepare", "predict", "score", "recount")
    )
    p.add_argument("folder", nargs="?", type=Path)
    p.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = p.parse_args()
    action, folder = args.action, args.folder
    if action == "recount":
        return recount()
    if folder is None:
        p.error("supply the private directory")
    if action == "roster":
        data = prior.encode(roster(folder))
        checked(data)
        sys.stdout.buffer.write(data)
        return
    remote = action == "predict"
    if remote:
        seed = sys.stdin.buffer.read(32)
        raw = sys.stdin.buffer.read()
    else:
        raw = (folder / "reliability-roster.json").read_bytes()
    obj = checked(raw)
    if action == "prepare":
        seed = secrets.token_bytes(32)
        with (folder / "reliability-seed").open("xb") as f:
            f.write(seed)
        print(prior.digest(seed), "reliability-seed")
        print(prior.digest(raw), "reliability-roster")
        return
    if not remote:
        seed = (folder / "reliability-seed").read_bytes()
    locks = pop.base.distinct(
        [
            (tag, h)
            for h, tag in [
                line.split()
                for line in (HERE / "seals.sha256").read_text().splitlines()
            ]
        ]
    )
    require(
        len(seed) == 32
        and prior.digest(seed) == locks["reliability-seed"] != locks["combined-seed"],
        "wrong or reused seed",
    )
    require(prior.digest(raw) == locks["reliability-roster"], "changed roster")
    model = prior.calibrated()
    seed = pop.base.key(seed, 0, "konly-reliability19")
    if remote:
        sys.stdout.buffer.write(
            prior.encode(predict(folder, seed, obj, args.workers, model))
        )
        return
    for arm in ("combined", "reliability"):
        h = locks[arm + "-forecasts"]
        require(len(h) == 64 and len(bytes.fromhex(h)) == 32, "missing commitments")
    raw = (folder / "reliability-forecasts.json").read_bytes()
    require(prior.digest(raw) == locks["reliability-forecasts"], "changed forecasts")
    print(
        json.dumps(
            report(
                seed, obj, model, json.loads(raw, object_pairs_hook=pop.base.distinct)
            ),
            sort_keys=True,
            allow_nan=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
