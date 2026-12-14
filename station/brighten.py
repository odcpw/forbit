"""Shadow search for recurrent low-amplitude brightenings in the rolling reserve."""

import fcntl
import json
import shutil
import sqlite3
import time
import traceback

import numpy as np

from common import (
    DATA,
    HERE,
    ROOT,
    archive_sources,
    atomic_write,
    fb,
    sha,
    utc,
    write_json,
)
import gpu
import nullsearch
import reserve
import screen
import transit

STORE = DATA / "brightening"
LIMIT = 3 * 2**30


def pulse(a, lower, upper):
    split = transit.PARAMS["last_training_quarter"]
    early = a[4] <= split
    peaks, seconds, trials = gpu.survey(a[:, early], lower, upper)
    result = gpu.refine(a, peaks, extended=lower >= 60)
    best = result["best"]
    p, d, e = (best[k] for k in ("period", "duration", "epoch"))
    # The proposal uses reversed, flattened flux. SAP stays in physical polarity,
    # so corroborating brightenings have a NEGATIVE ordinary SAP transit depth.
    checks = []
    flags = []
    for label, part in (("early", a[:, early]), ("later", a[:, ~early])):
        rows = transit.events(part, p, d, e)
        stats = transit.estimate(rows)
        good = [
            r
            for r in rows
            if r["points"] >= 3
            and (r["sap_ppm"] or 0) < 0
            and (r["depth_ppm"] or 0) > 0
        ]
        quarters = len({r["quarter"] for r in good})
        if (
            (stats["snr"] or 0) < (6 if label == "early" else 5)
            or quarters < 2
            or len(good) < max(2, len(rows) * 0.65)
        ):
            flags.append(label + " recurrence or aperture support weak")
        if len(rows) >= 3:
            trimmed = sorted(rows, key=lambda r: r["depth_ppm"] or 0)[:-1]
            if (transit.estimate(trimmed)["snr"] or 0) < 3:
                flags.append(label + " dominated by one event")
        checks.append(dict(**stats, corroborated=len(good), quarters=quarters))
    if best["snr"] < 10 or d / p > 0.09 or d <= 0.05:
        flags.append("Weak or atypical pulse width")
    if not flags and abs(checks[0]["depth"] - checks[1]["depth"]) > 4 * np.hypot(
        *(v["error"] for v in checks)
    ):
        flags.append("Inconsistent amplitudes")
    return dict(
        period=p,
        epoch=e,
        hours=24 * d,
        early=checks[0],
        later=checks[1],
        flags=flags,
        seconds=seconds,
        trials=trials,
    )


def search(k, raw):
    a, ra, dec, _ = screen.unpack(k, raw)
    early = a[4] <= transit.PARAMS["last_training_quarter"]
    if (
        min(early.sum(), (~early).sum()) < 800
        or np.ptp(a[0, early]) < 180
        or np.ptp(a[0, ~early]) < 60
    ):
        return dict(state="coverage")
    # Keep the standard quality cuts, including the upward single-cadence clip.
    a[1] = 2 - a[1]
    peaks = [pulse(a, lo, hi) for lo, hi in ((0.7, 60), (60, 300))]
    return dict(
        ra=ra,
        dec=dec,
        peaks=peaks,
        state="repeat" if any(not p["flags"] for p in peaks) else "screened",
    )


def permitted():
    trial = DATA / "blind-noise-v1/status.json"
    if trial.exists() and json.loads(trial.read_bytes())["state"] not in (
        "Enrolling fresh arrivals",
        "Complete",
    ):
        return "Yielding to calibration"
    old = DATA / "null-search/status.json"
    if (
        old.exists()
        and json.loads(old.read_bytes())["state"] != "Waiting or sample complete"
    ):
        return "Yielding to controls"
    if shutil.disk_usage(ROOT).free < 140 * 2**30 or not nullsearch.cool():
        return "Thermal or storage pause"


def main():
    STORE.mkdir(exist_ok=True)
    lock = (STORE / "worker.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    version = dict(
        files=archive_sources(
            [
                HERE / f
                for f in (
                    "brighten.py",
                    "gpu.py",
                    "screen.py",
                    "fold.cu",
                    "../engine/transit.py",
                )
            ]
        ),
        deps=fb.versions(),
        fnp=sha(next((HERE.parent / "fnp/fnp_python").glob("*.so"))),
        grid=gpu.GRID_VERSION,
    )
    key = fb.identity(version)
    write_json(STORE / (key + ".json"), version)
    db = sqlite3.connect(STORE / (key + ".sqlite"))
    db.execute(
        "create table if not exists curves(kic text primary key,stamp text,input text,state text,doc text)"
    )
    seen = {v[0] for v in db.execute("select kic from curves")}
    last = 0

    def status(state):
        counts = dict(db.execute("select state,count(*) from curves group by state"))
        signals = []
        for k, stamp, h, raw in db.execute(
            "select kic,stamp,input,doc from curves where state='repeat' order by stamp desc limit 12"
        ):
            for p in json.loads(raw)["peaks"]:
                if not p["flags"]:
                    signals.append(dict(kic=k, stamp=stamp, input=h, **p))
        write_json(
            STORE / "status.json",
            dict(
                version=key,
                state=state,
                stamp=utc(),
                counts=counts,
                searched=counts.get("screened", 0) + counts.get("repeat", 0),
                signals=signals,
                promoted=False,
            ),
        )

    while True:
        pause = permitted()
        items = (
            []
            if pause
            else [item for item in reserve.inventory() if item.kic not in seen]
        )
        if not items:
            status(pause or "Waiting for arrivals")
            time.sleep(20 if pause else 5)
            continue
        item = items[0]
        try:
            raw = item.read()
        except FileNotFoundError:
            continue
        try:
            result = search(item.kic, raw)
        except (ValueError, ArithmeticError) as exc:
            traceback.print_exc()
            result = dict(state="invalid", reason=str(exc)[:200])
        if result["state"] == "repeat":
            if sum(p.stat().st_size for p in STORE.glob("*.fits")) + len(raw) > LIMIT:
                status("Evidence cache full")
                time.sleep(600)
                continue
            atomic_write(STORE / (item.digest + ".fits"), raw)
        with db:
            db.execute(
                "insert into curves values(?,?,?,?,?)",
                (
                    item.kic,
                    utc(),
                    item.digest,
                    result["state"],
                    json.dumps(result, allow_nan=False),
                ),
            )
        seen.add(item.kic)
        if time.monotonic() - last >= 15:
            status("Shadow search")
            last = time.monotonic()
        time.sleep(0.4)


if __name__ == "__main__":
    main()
