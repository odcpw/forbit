"""Coverage-first paired TESS experiment. No search, writes to station DB or promotion."""

from collections import Counter
import argparse
from pathlib import Path
import sys

import astropy
from astropy.io import fits
import numpy as np
import scipy
from scipy.signal import lfilter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from timing import (
    acquire,
    coverage,
    digest,
    load,
    ranks,
    require,
    roster,
    sha,
    timing,
    write,
)


def plan():
    paths = [
        "Protocol.md",
        "enroll.py",
        "timing.py",
        "experiment.py",
        "roster.json",
        "../round-eight/transfer/spoc.py",
        "../calibration23/ranks.py",
        "../../station/calibration_plan.py",
        "../../station/archive_space.py",
    ]
    return dict(
        inputs={p: sha((HERE / p).read_bytes()) for p in paths},
        python=sys.version.split()[0],
        astropy=astropy.__version__,
        numpy=np.__version__,
        scipy=scipy.__version__,
    )


def rank_spec(r):
    return dict(
        host=str(r["tic"]),
        stars=164247,
        period_days=r["period"],
        duration_hours=r["hours"],
        detector_sha256=digest(plan()),
        forecast_sha256=digest(r),
        blocks=[[p] for p in r["products"]],
    )


def registration():
    return dict(
        protocol=plan(),
        series={
            str(r["tic"]): ranks.lock(rank_spec(r))
            for r in roster()
            if len(r["sectors"]) == 10
        },
    )


def check_plan():
    enrolled = load(HERE / "registration.json")
    require(enrolled == registration(), "changed experiment or software")
    return digest(enrolled)


def lock(folder):
    doc = dict(registration=check_plan(), rows=coverage(folder, save=True))
    write(folder / "coverage.json", doc)
    print(sha((folder / "coverage.json").read_bytes()))


def measure(f, err, blocks):
    ids = np.concatenate([x.reshape(-1) for _, x in blocks])
    y = f[ids]
    errors = err[ids]
    if not (
        np.all(np.isfinite(y) & (y > 0)) and np.all(np.isfinite(errors) & (errors > 0))
    ):
        return dict(status="invalid locked flux", scores=[], wins=0)
    norm = np.median(y)
    contrasts = []
    for _, loc in blocks:
        med = np.median(f[loc] / norm, axis=-1)
        contrasts.append((0.5 * (med[:, 0] + med[:, 2]) - med[:, 1]) * 1e6)
    wins = sum(int(x[0] > max(0, *x[1:])) for x in contrasts)
    return dict(
        status="scored", scores=np.median(contrasts, axis=0).tolist(), wins=wins
    )


def noise(tic, sector, length):
    seed = int(sha(f"coverage24/{tic}/{sector}/noise".encode())[:16], 16)
    rng = np.random.Generator(np.random.PCG64(seed))
    eps = rng.normal(size=length)
    phi = np.exp(-0.1)
    eps[1:] *= np.sqrt(1 - phi * phi)
    return 1 + 0.001 * (lfilter([1], [1, -phi], eps) + rng.normal(size=length))


def reduce_one(folder, r, visit, name):
    rec, blocks = timing(folder, r, visit["sector"], name)
    require(rec == visit, "support mismatch during reveal")
    base = dict(sector=rec["sector"], cycles=rec["cycles"])
    simulated = r["cohort"] in ("planet", "binary")
    if rec["status"] != "covered":
        blank = dict(**base, status=rec["status"], scores=[], wins=0)
        return blank, blank if simulated else None
    with fits.open(folder / "fits" / name, memmap=True) as hdus:
        table = hdus[1].data
        result = measure(table["PDCSAP_FLUX"], table["PDCSAP_FLUX_ERR"], blocks)
        null = (
            measure(
                noise(r["tic"], rec["sector"], len(table)), np.ones(len(table)), blocks
            )
            if simulated
            else None
        )
    return dict(**base, **result), dict(**base, **null) if simulated else None


def validate(r, rec, out):
    require(
        rec["sector"] == out["sector"] and rec["cycles"] == out["cycles"],
        "sector or cycles",
    )
    require(
        out["status"]
        in (
            ("invalid locked flux", "scored")
            if rec["status"] == "covered"
            else (rec["status"],)
        ),
        "status",
    )
    require(type(out["wins"]) is int and 0 <= out["wins"] <= out["cycles"], "wins")
    require((out["status"] == "scored") == bool(out["scores"]), "scores")
    rank = ranks.rank(out["scores"], r["slots"])
    return dict(
        measured=bool(out["scores"]),
        trigger=rank == 1,
        persistent=rank == 1 and 2 * out["wins"] > out["cycles"],
    )


def series(r, visits, obs):
    spec = rank_spec(r)
    key = load(HERE / "registration.json")["series"][spec["host"]]
    batch = dict(
        seal=key,
        forecast_sha256=spec["forecast_sha256"],
        detector_sha256=spec["detector_sha256"],
        rows=[],
    )
    for products, meta, v in zip(spec["blocks"], visits, obs, strict=True):
        batch["rows"].append(
            dict(
                host=spec["host"],
                products=products,
                source_sha256=[meta.get("sha256")],
                pairs=meta["cycles"],
                scores=v["scores"],
            )
        )
    return ranks.score(spec, key, batch)


def summary(lock, rows):
    stats = {}
    series_results = {}
    by_tic = {}
    for r, host, outputs in zip(roster(), lock["rows"], rows, strict=True):
        require(host["tic"] == r["tic"] == outputs["tic"], "misaligned host")
        visits = host["visits"]
        require(
            r["sectors"] == [v["sector"] for v in visits]
            and host["latest"] == r["sectors"][-1]
            and host["chosen"]
            == max(visits, key=lambda v: (v["cycles"], v["offsets"], v["sector"]))[
                "sector"
            ],
            "changed choice",
        )
        simulated = r["cohort"] in ("planet", "binary")
        require(("noise" in outputs) == simulated, "noise group")
        for key in ["observed"] + (["noise"] if simulated else []):
            label = r["cohort"] if key == "observed" else "noise"
            obs = outputs[key]
            flags = {
                v["sector"]: validate(r, meta, v)
                for meta, v in zip(visits, obs, strict=True)
            }
            a, b = (flags[host[k]] for k in ("latest", "chosen"))
            if key == "observed":
                by_tic[r["tic"]] = b
            group = stats.setdefault(label, Counter())
            group["hosts"] += 1
            group["switched"] += int(host["latest"] != host["chosen"])
            group["joint"] += a["measured"] and b["measured"]
            for flag in ("measured", "trigger", "persistent"):
                group["latest_" + flag] += a[flag]
                group["chosen_" + flag] += b[flag]
                group[flag + "_gains"] += b[flag] and not a[flag]
                group[flag + "_losses"] += a[flag] and not b[flag]
                group[flag + "_joint_gains"] += (
                    a["measured"] and b[flag] and not a[flag]
                )
                group[flag + "_joint_losses"] += (
                    b["measured"] and a[flag] and not b[flag]
                )
            if len(visits) == 10 and key == "observed":
                series_results[str(r["tic"])] = series(r, visits, obs)
    pairs = Counter()
    for r in roster():
        if r["cohort"] == "near":
            src, near = (by_tic[r[k]] for k in ("origin", "tic"))
            pairs["both_measured"] += near["measured"] and src["measured"]
            pairs["both_triggered"] += near["trigger"] and src["trigger"]
            pairs["both_persistent"] += near["persistent"] and src["persistent"]
    return dict(groups=stats, pairs=pairs, series=series_results, promoted=False)


def read_lock():
    raw = (HERE / "coverage.json").read_bytes()
    key = (HERE / "coverage.sha256").read_text().strip()
    require(sha(raw) == key, "changed coverage seal")
    data = load(HERE / "coverage.json")
    require(data["registration"] == check_plan(), "mismatched registration")
    return key, data


def reveal(folder, replay=False):
    key, locked = read_lock()
    require(
        (folder / "coverage.json").read_bytes()
        == (HERE / "coverage.json").read_bytes(),
        "unpublished lock",
    )
    require(
        coverage(folder) == locked["rows"],
        "missing or changed receipt, support or input",
    )
    if not replay:
        write(folder / "consumed.json", dict(coverage=key))
    rows = []
    for r, host in zip(roster(), locked["rows"], strict=True):
        out = dict(tic=r["tic"], observed=[])
        for visit, name in zip(host["visits"], r["products"], strict=True):
            value, sim = reduce_one(folder, r, visit, name)
            out["observed"].append(value)
            if sim is not None:
                out.setdefault("noise", []).append(sim)
        rows.append(out)
    doc = dict(coverage=key, rows=rows, summary=summary(locked, rows))
    if replay:
        require(doc == load(HERE / "results.json"), "replay mismatch")
    else:
        write(folder / "results.json", doc)
    print("verified" if replay else "scored", len(rows), "hosts", digest(doc))


def recount():
    key, locked = read_lock()
    doc = load(HERE / "results.json")
    require(
        key == doc["coverage"] and doc["summary"] == summary(locked, doc["rows"]),
        "bad totals",
    )
    for label, v in doc["summary"]["groups"].items():
        print(
            label,
            *[
                v[k]
                for k in (
                    "hosts",
                    "latest_measured",
                    "chosen_measured",
                    "latest_trigger",
                    "chosen_trigger",
                    "chosen_persistent",
                )
            ],
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["register", "acquire", "lock", "reveal", "replay", "recount"]
    )
    parser.add_argument("folder", type=Path, nargs="?")
    args = parser.parse_args()
    if args.action == "register":
        write(HERE / "registration.json", registration())
    elif args.action == "recount":
        recount()
    else:
        require(args.folder is not None, "missing private folder")
        check_plan()
        if args.action == "acquire":
            acquire(args.folder)
        elif args.action == "lock":
            lock(args.folder)
        else:
            reveal(args.folder, args.action == "replay")
