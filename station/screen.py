"""Stream verified stitched tables and rank targets before full downloads."""

import fcntl
import hashlib
import io
import shutil
import threading
import traceback
import reserve
from urllib.request import Request, urlopen
from common import *
from archive import kbonus, KOI, TCE, pointer
from astropy.io import fits
import numpy as np
import transit
import gpu
import programs, science

LIMIT = reserve.RANGE_BYTES
PARALLEL = 8
CACHE = DATA / "shortlist"
CACHE.mkdir(exist_ok=True)


def fetch(k):
    url = kbonus(k)
    start = time.monotonic()
    if pointer(url).exists():
        # Reuse a complete curve already retained by a follow-up worker.
        item = get(url)
        with (RAW / item["sha256"]).open("rb") as stream:
            return stream.read(LIMIT), time.monotonic() - start
    with urlopen(
        Request(
            url,
            headers={
                "User-Agent": "fOrbit/0.2 private research",
                "Range": f"bytes=0-{LIMIT - 1}",
            },
        ),
        timeout=75,
    ) as response:
        if response.status == 206 and not response.headers["Content-Range"].startswith(
            "bytes 0-"
        ):
            raise ValueError("Bad byte range")
        data = response.read(LIMIT)
    return data, time.monotonic() - start


def unpack(k, raw, transform=None):
    with fits.open(io.BytesIO(raw), memmap=False) as h:
        a = h[0].header
        if (
            a["HLSPID"] != "KBONUS-BKG"
            or a["KEPLERID"] != int(k)
            or h[1].name != "LIGHTCURVE_STITCHED"
        ):
            raise ValueError("Product mismatch")
        info = h[1].fileinfo()
        n = info["datLoc"] + info["datSpan"]
        if (
            len(raw) < n
            or any(u.verify_checksum() != 1 for u in (h[0], h[1]))
            or h[1].verify_datasum() != 1
        ):
            raise ValueError("Stitched table checksum failed")
        # The pinned table is a flat numeric record array. Avoid rebuilding the
        # entire FITS column description at each quarter slice. Respect scaling
        # or variable columns if the archive later changes its representation.
        data = h[1].data
        if not any(
            v.bscale is not None
            or v.bzero is not None
            or v.null is not None
            or str(v.format)[-1] not in "DEJKI"
            for v in h[1].columns
        ):
            data = np.asarray(data)
        if transform is not None:
            data = data.copy()
            transform(h, data)
        arr = gpu.series(data, "observed")
        return arr, a["RA_OBJ"], a["DEC_OBJ"], n


def evaluate(data, peaks, polish=False):
    # Short local CPU fits on the six proposed periods. No full CPU sweep here.
    result = gpu.refine(data, peaks)
    best = result["best"]
    a, b = result["training"], result["holdout"]
    timing = None
    if polish and (a["snr"] or 0) >= 5 and a["n"] >= 5:
        early = data[4] <= transit.PARAMS["last_training_quarter"]
        timing = science.refine_ephemeris(data[:, early], best)
        if timing:
            best = dict(best, **timing)
            args = [best[k] for k in ("period", "duration", "epoch")]
            a, b = [
                transit.estimate(transit.events(part, *args))
                for part in (data[:, early], data[:, ~early])
            ]
    flags = []
    if best["snr"] < 9 or (a["snr"] or 0) < 5:
        flags.append("Weak early signal")
    if (b["snr"] or 0) < 5 or b.get("positive", 0) < 0.6 * b["n"]:
        flags.append("Weak later signal")
    if min(a["n"], b["n"]) < 5:
        flags.append("Sparse events")
    if (b["depth"] or 0) > 30000 or best["duration"] / best["period"] > 0.15:
        flags.append("Deep or broad eclipse")
    if not flags and abs(a["depth"] - b["depth"]) > 4 * np.hypot(
        a["error"], b["error"]
    ):
        flags.append("Changing depth")
    shape = None
    if polish and not flags:
        from follow import shape_stats

        shape = shape_stats(data, best["period"], best["duration"], best["epoch"])
        flags.extend(shape["flags"])
    return dict(
        period=best["period"],
        hours=best["duration"] * 24,
        epoch=best["epoch"],
        training=a,
        holdout=b,
        flags=flags,
        bls_snr=best["snr"],
        **(
            {"timing_fit": timing, "initial": result["best"], "shape": shape}
            if polish
            else {}
        ),
    )


def control(a, seed, round_no):
    """Known injections or sign reversal in training data only. Never enter science rows."""
    test = a[:, a[4] <= transit.PARAMS["last_training_quarter"]]
    cycle = [0, 1000, 2500, 500, 5000, 250]
    depth = cycle[round_no]
    rng = np.random.default_rng(int(seed[:16], 16) + round_no)
    p = np.exp(rng.uniform(np.log(1.25), np.log(22)))
    t = test[0, 0] + rng.uniform(0, p)
    d = 0.07 * (p / 3) ** (1 / 3)
    if depth == 0:
        test[1] = 2 - test[1]
    else:
        test[1, abs((test[0] - t + p / 2) % p - p / 2) < d / 2] -= depth * 1.0e-6
    peaks, sec, trials = gpu.survey(test)
    result = dict(
        ppm=depth,
        seconds=round(sec, 5),
        trials=trials,
        peaks=peaks,
        grid=gpu.GRID_VERSION,
    )
    if depth:
        return dict(
            result,
            period=p,
            duration=d,
            epoch=t,
            recovered=bool(min(abs(x / p - 1) for x in peaks) < 0.0002),
        )
    # Inverted flux should rarely yield high significance in both windows.
    inv = a.copy()
    inv[1] = 2 - inv[1]
    return dict(result, passed=not bool(evaluate(inv, peaks, polish=True)["flags"]))


def extended(data, peaks):
    # Fit only the early data. Test the fixed prediction even when just one late event is available.
    refit = gpu.refine(data, peaks, extended=True)
    best = refit["best"]
    period, d, epoch = [best[k] for k in ("period", "duration", "epoch")]
    rows = transit.events(data, period, d, epoch)
    early = [v for v in rows if v["quarter"] <= transit.PARAMS["last_training_quarter"]]
    late = [v for v in rows if v["quarter"] > transit.PARAMS["last_training_quarter"]]

    def good(v):
        return (
            (v["sap_ppm"] or 0) > 0
            and v["depth_ppm"] > 3 * v["error_ppm"]
            and v["points"] >= 4
        )

    a, b = refit["training"], refit["holdout"]
    if len(late) == 1:
        v = late[0]
        b.update(
            depth=v["depth_ppm"],
            error=v["error_ppm"],
            snr=round(v["depth_ppm"] / v["error_ppm"], 3),
        )
    flags = []
    if (
        best["snr"] < 12
        or (a["snr"] or 0) < 6
        or sum(map(good, early)) < max(3, len(early) * 0.7)
    ):
        flags.append("Weak early events")
    if (b["snr"] or 0) < (8 if len(late) == 1 else 5) or sum(map(good, late)) < max(
        1, 0.7 * len(late)
    ):
        flags.append("Weak later events")
    if not flags and (
        max(a["depth"], b["depth"]) > 30000
        or abs(a["depth"] - b["depth"]) > 4 * np.hypot(a["error"], b["error"])
    ):
        flags.append("Deep or inconsistent events")
    return dict(
        period=period,
        hours=d * 24,
        epoch=epoch,
        training=a,
        holdout=b,
        flags=flags,
        peaks=peaks,
        bls_snr=best["snr"],
        events=rows,
    )


def propose(
    k,
    raw,
    pending=None,
    group="deep",
    known=(),
    transform=None,
    grid_version=gpu.GRID_VERSION,
):
    a, ra, dec, n = unpack(k, raw, transform)
    original = a
    a, removed = science.subtract(original, known) if known else (a, [])
    early = a[4] <= transit.PARAMS["last_training_quarter"]
    doc = dict(
        kic=int(k),
        kind="Kepler",
        ra=ra,
        dec=dec,
        title="KIC " + k,
        points=a.shape[1],
        bytes=n,
        url=kbonus(k),
        sha256=hashlib.sha256(raw[:n]).hexdigest(),
        mode="simulation" if transform is not None else "observed",
        screen=True,
        program=group,
        planets=known,
        removed=removed,
    )
    if min(early.sum(), (~early).sum()) < 800 or np.ptp(a[0, early]) < 100:
        return dict(
            doc,
            profile=science.describe(original, known, False, None)
            if original.shape[1] > 0
            else {},
            status="Insufficient data",
            flags=["Insufficient clean samples"],
            trials=0,
        )
    peaks, sec, trials = gpu.survey(a[:, early], grid_version=grid_version)
    doc["grid"] = grid_version
    result = evaluate(a, peaks, polish=True)
    doc["primary"] = dict(result, peaks=peaks)
    doc["path"] = "Direct"
    doc["trials"] = trials
    if result["flags"]:
        alt = gpu.conditioned(a, result)
        train = alt[:, alt[4] <= transit.PARAMS["last_training_quarter"]]
        if train.shape[1] >= 800:
            other, dt, trials = gpu.survey(train, grid_version=grid_version)
            sec += dt
            doc["trials"] += trials
            second = evaluate(alt, other, polish=True)
            doc["masked"] = dict(second, peaks=other)
            if not second["flags"]:
                result, peaks = second, other
                doc["path"] = "Masked"
    if known and any(
        abs(result["period"] / v["period"] / ratio - 1) < 0.002
        for v in known
        for ratio in (1, 0.5, 2, 3, 1 / 3)
    ):
        if not result["flags"]:
            result = dict(result, flags=["Known-period alias"])
    profile = science.describe(original, known, group in ("long", "hidden"), result)
    if np.ptp(a[0, early]) >= 180 and np.ptp(a[0, ~early]) >= 60:
        distant, dt, trials = gpu.survey(
            a[:, early], 60, 300, grid_version=grid_version
        )
        sec += dt
        doc["trials"] += trials
        ext = extended(a, distant)
        if not ext["flags"]:
            cats = {name: get(url, "csv") for name, url in [("koi", KOI), ("tce", TCE)]}
            ext["catalogs"] = cats
            ext["aliases"] = transit.nearby(
                fb.files(cats), int(k), ra, dec, ext["period"]
            )
            if any(x["ratio"] for x in ext["aliases"]):
                ext["flags"].append("Catalogue overlap")
        doc["extended"] = ext
    if pending is not None:
        pending.append((k, a, doc["sha256"], int(doc["sha256"][-5:], 16) % 6))
    # One reproducibly selected negative per hundred for auditing selection bias.
    audit = int(doc["sha256"][:8], 16) % 100 == 0
    status = "GPU rejected" if result["flags"] else "Queued for review"
    if audit and result["flags"]:
        status = "Audit queued"

    def curve(arr):
        p = result["period"]
        x = ((arr[0] - result["epoch"] + p / 2) % p - p / 2) / (result["hours"] / 24)
        bins = np.digitize(x, np.linspace(-2, 2, 49))
        return [
            round(float((arr[1, bins == i].mean() - 1) * 1e6), 2)
            if np.any(bins == i)
            else None
            for i in range(1, 49)
        ]

    return dict(
        doc,
        **result,
        profile=profile,
        early_plot=curve(a[:, early]),
        late_plot=curve(a[:, ~early]),
        peaks=peaks,
        seconds=round(sec, 5),
        status=status,
    )


def snapshot():
    files = [
        HERE / n
        for n in (
            "screen.py",
            "gpu.py",
            "follow.py",
            "fold.cu",
            "common.py",
            "science.py",
            "programs.py",
            "reserve.py",
        )
    ] + fb.SOURCES
    source = archive_sources(files)
    return dict(
        source=source,
        versions=fb.versions(),
        fnp=sha(next((HERE.parent / "fnp/fnp_python").glob("*.so"))),
    )


def finish(c, k, raw, elapsed, version, pending):
    star = c.execute("select program,planets from stars where kic=?", (k,)).fetchone()
    group = star["program"] if star else "deep"
    known = json.loads(star["planets"]) if star else []
    r = propose(k, raw, pending, group, known)
    doc = dict(
        version,
        created=utc(),
        result=r,
        params=dict(kic=int(k), mode="observed"),
        inputs=dict(
            curve=dict(url=r["url"], sha256=r["sha256"], bytes=r["bytes"], range=True)
        ),
    )
    id = fb.identity(doc)
    approved = r["status"] in ("Queued for review", "Audit queued")
    profile = dict(r["profile"])
    if r.get("extended") and not r["extended"]["flags"]:
        profile["extended"] = r["extended"]
    if approved or profile.get("flag") or profile.get("extended"):
        p = CACHE / (id + ".fits")
        atomic_write(p, raw[: r["bytes"]])
    with c:
        prev_screen = c.execute("SELECT id FROM screens WHERE kic=?", (k,)).fetchone()
        programs.profile(c, k, profile, id, doc["created"], group)
        c.execute(
            "insert or replace into program_runs values(?,?,?,?,?)",
            (k, group, doc["created"], r.get("seconds", 0), id),
        )
        c.execute(
            """INSERT INTO screens VALUES(?,?,?,?,?,?,?,?,?)
            ON CONFLICT(kic) DO UPDATE SET id=excluded.id, stamp=excluded.stamp,
            trials=excluded.trials, seconds=excluded.seconds, fetch=excluded.fetch,
            promoted=excluded.promoted, audit=excluded.audit, doc=excluded.doc""",
            (
                id,
                k,
                doc["created"],
                r["trials"],
                r.get("seconds", 0),
                elapsed,
                int(approved),
                int(r["status"] == "Audit queued"),
                json.dumps(doc, allow_nan=False),
            ),
        )
        if prev_screen and prev_screen[0] != id:
            c.execute("DELETE FROM records WHERE id=?", (prev_screen[0],))
        c.execute(
            "INSERT OR IGNORE INTO records VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",
            (
                id,
                r["title"],
                "kepler",
                doc["created"],
                r["ra"],
                r["dec"],
                r["status"],
                r.get("period"),
                0,
                0,
                r.get("holdout", {}).get("snr") or 0,
                "",
            ),
        )
        if approved:
            push(
                c,
                "confirm",
                k,
                1 if r["flags"] else 100 + (r["holdout"]["snr"] or 0),
                dict(screen=id),
            )
        c.execute(
            "UPDATE jobs SET finished=?,error=NULL WHERE lane='kepler' AND key=?",
            (time.time(), k),
        )
    print(
        k,
        r["status"],
        r.get("seconds"),
        "s CUDA",
        round(elapsed, 1),
        "s fetch",
        flush=True,
    )
    return r


def main():
    lock = (DATA / "kepler.lock").open("w")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    c = connect()
    version = snapshot()
    state = dict(
        lane="kepler", state="Starting", since=utc(), target="", done=0, active=0
    )

    def beat():
        while True:
            try:
                write_json(DATA / "kepler.json", dict(state, utc=utc()))
            except OSError:
                pass
            time.sleep(3)

    threading.Thread(target=beat, daemon=True).start()
    from collections import deque
    from concurrent.futures import ThreadPoolExecutor

    pending = deque(maxlen=12)
    # At most one control may compete with live work. GPU batches still share
    # cuda.lock. The screen thread owns all database writes and budget changes.
    pool = ThreadPoolExecutor(max_workers=1, thread_name_prefix="calibration")
    running = None
    calibration_budget = 0.0
    next_sample = 0
    while True:
        if shutil.disk_usage(ROOT).free < 120 * 2**30:
            state.update(state="Storage pause")
            time.sleep(60)
            continue
        if running and running.done():
            try:
                info = running.result()
                calibration_budget -= info["seconds"]
                with c:
                    c.execute("INSERT OR IGNORE INTO controls VALUES(?,?,?,?,?,?)",
                              (target, index, info["trials"], info["seconds"], utc(), json.dumps(info)))
            except Exception:
                traceback.print_exc()
            running = None
        if not running and pending and calibration_budget >= 0.8:
            target, data, seed, index = pending.popleft()
            running = pool.submit(control, data, seed, index)
        state["calibrating"] = target if running else None
        items = reserve.inventory()
        now = time.time()
        try:
            source = json.loads((DATA / "prefetch.json").read_text())
        except (FileNotFoundError, ValueError):
            source = {}
        size = sum(i.size for i in items)
        state.update(
            active=source.get("active", 0), buffer_bytes=size, buffer_files=len(items)
        )
        item = None
        if items:
            focus = {
                r[0]
                for r in c.execute(
                    "SELECT key FROM jobs WHERE lane='kepler' AND finished IS NULL AND rank>=9999"
                )
            }
            priority = next((i for i in items if i.kic in focus), None)
            # Maintain a rolling supply, with occasional screens during initial fill.
            # If deliveries stop or there are no fresh targets, release the reserve.
            draining = reserve.releasing(items, source, now)
            if priority or size >= reserve.TARGET or draining or now >= next_sample:
                item = priority or items[0]
                next_sample = now + 60
            phase = (
                "Using reserve"
                if draining
                else "Filling buffer"
                if reserve.filling(size)
                else "Buffer ready"
            )
        else:
            phase = "Waiting for data"
        state.update(state=phase, target=f"{len(items)} ready · {size / 1e9:.2f} GB")
        if item is not None:
            k = item.kic
            job = c.execute(
                "select attempts,finished,due from jobs where lane='kepler' and key=?",
                (k,),
            ).fetchone()
            if not job or job["finished"] is not None or job["due"] > now:
                # A crash after DB commit may have left the file in place.
                item.path.unlink(missing_ok=True)
                continue
            try:
                state.update(state="Processing", target="KIC " + k, began=utc())
                raw = item.read()
                r = finish(c, k, raw, item.elapsed, version, pending)
                calibration_budget = min(
                    5.0, calibration_budget + r.get("seconds", 0) / 9
                )
                state.update(done=state["done"] + 1, last=k, program=r["program"])
            except Exception as exc:
                traceback.print_exc()
                reserve.retry(c, k, job["attempts"], exc)
            # Remove only after the result or retry was committed.
            item.path.unlink(missing_ok=True)
            continue
        time.sleep(1)


if __name__ == "__main__":
    main()
