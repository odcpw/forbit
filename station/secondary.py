"""Replay observed Kepler data for private review. No survey writes or promotions."""

from contextlib import closing
from hashlib import sha256
import json
import subprocess
import time
from types import SimpleNamespace
import zlib

from common import HERE, archive_sources, fb, utc
import gpu
import nullsearch
import pulse_v2 as pulse
import reservoir as store
import screen
import science
import timing_trial
from secondary_view import NAME, eligible, reserved_gaia


def initialize(db, source, wide_hash):
    plan = dict(
        source=nullsearch.version(),
        extra=archive_sources(
            [
                HERE / f
                for f in (
                    "secondary.py",
                    "secondary_view.py",
                    "pulse_v2.py",
                    "pulse_bank.py",
                    "timing_trial.py",
                    "science.lock",
                )
            ]
        ),
        wide=wide_hash,
        shadow=source.execute(
            "select version from protocol order by start desc limit 1"
        ).fetchone()[0],
        policy="Exploratory only. Fresh blind validation and manual approval required for any change.",
    )
    version = fb.identity(plan)
    db.executescript("""
        create table if not exists protocols(version text primary key,doc text);
        create table if not exists progress(version text,source text,last int,totals text,
            primary key(version,source));
        create table if not exists leads(version text,k text,digest text,channel text,stamp text,
            period real,doc text,primary key(version,k,digest,channel));
    """)
    with db:
        db.execute(
            "insert or ignore into protocols values(?,?)", (version, json.dumps(plan))
        )
    return version, plan["shadow"]


def observed(index, k, digest):
    row = index.execute("select id,doc from screens where kic=?", (k,)).fetchone()
    if not row:
        return None
    key, raw = row
    report = json.loads(raw)
    result = report["result"]
    if (
        result["mode"] != "observed"
        or result["kic"] != int(k)
        or result["sha256"] != digest
        or fb.identity(report) != key
    ):
        raise ValueError("Unverified observed screen")
    return key, result


def timing(data, result, detectors):
    """Replay only timing-sensitive vetoes, using the original early peak list."""
    if not result["flags"]:
        return [], 0
    leads = []
    attempts = 0
    if result["planets"]:
        data = science.subtract(data, result["planets"])[0]
    for path in ("primary", "masked"):
        prior = result.get(path)
        if not prior or not prior["flags"] or prior["initial"]["snr"] < 9:
            continue
        # A successful narrow timing fit is identical under the relaxed bound.
        if prior["timing_fit"]:
            continue
        curve = data if path == "primary" else gpu.conditioned(data, result["primary"])
        peaks = prior["peaks"]
        base = gpu.refine(curve, peaks)
        attempts += 1
        fits = []
        for detector in detectors:
            detector.gpu = SimpleNamespace(refine=lambda a, p: base)
            fits.append(detector.evaluate(curve, peaks, polish=True))
        narrow, wide = fits
        if any(
            narrow[field] != prior[field]
            for field in (
                "initial",
                "flags",
                "period",
                "epoch",
                "hours",
                "training",
                "holdout",
            )
        ):
            raise ValueError("Original timing veto did not reproduce")
        if narrow["flags"] and wide["timing_fit"] and not wide["flags"]:
            leads.append(
                (
                    "timing-" + path,
                    wide["period"],
                    dict(peaks=peaks, narrow=narrow, wide=wide),
                )
            )
    return leads, attempts


def replay(k, digest, blob, result, detectors):
    raw = zlib.decompress(blob)
    if sha256(raw).hexdigest() != digest:
        raise ValueError("Kepler cache digest mismatch")
    arrays = []
    data, _, _, size = screen.unpack(
        k, raw, lambda h, d: arrays.append(pulse.series(d))
    )
    if size != result["bytes"]:
        raise ValueError("Wrong stitched table length")
    a = arrays[0]
    counts = dict(observed=1)
    leads = []
    if pulse.coverage(a):
        counts["compared"] = 1
        pair = pulse.compare(a)
        for arm in ("baseline", "candidate"):
            fit = pair[arm]
            if fit["passed"]:
                # The frozen comparison records the veto but omits late statistics.
                p = fit["peak"]
                p["later"] = pulse.bank.events(
                    a[:, a[4] > pulse.bank.SPLIT],
                    p["period"],
                    p["epoch"],
                    p["width"],
                    p["shape"],
                )
                counts[arm] = 1
                channel = "expanded" if arm == "candidate" else "box"
                peer = pair["baseline" if arm == "candidate" else "candidate"]
                leads.append(
                    (
                        channel,
                        p["period"],
                        dict(
                            pulse=p,
                            tested=fit["tested"],
                            other_stage=peer["stage"],
                            box_seeds=pair["box_seeds"],
                            matched_seeds=pair["matched_seeds"],
                        ),
                    )
                )
    else:
        counts["coverage_skipped"] = 1
    try:
        extra, attempts = timing(data, result, detectors)
    except (ArithmeticError, ValueError, IndexError) as exc:
        # A failed transit replay can't erase a separately measured brightening.
        print("timing", digest, str(exc)[:140], flush=True)
        counts["timing_errors"] = 1
        return leads, counts
    counts.update(timing_fits=attempts, timing_leads=len(extra))
    return leads + extra, counts


def shadow_lead(source, shadow, serial, k, digest):
    row = source.execute(
        """select stamp,doc from measured
        where mission='kepler' and version=? and serial=? and k=? and digest=?""",
        (shadow, serial, k, digest),
    ).fetchone()
    if not row:
        return []
    stamp, raw = row
    doc = json.loads(raw)
    signal = doc.get("pulse")
    if (
        doc.get("state") != "Shadow search"
        or doc.get("name") != "KIC " + k
        or not signal
        or not signal["passed"]
    ):
        return []
    return [
        (
            "alternate",
            signal["period"],
            dict(pulse=signal, measured=stamp, source=shadow),
        )
    ]


def advance(db, index, source, version, shadow, reserved, detectors=None):
    """Commit the cursor with its evidence. Never pin rolling input for research."""
    lane = "replay" if detectors else "archive"
    progress = db.execute(
        "select last,totals from progress where version=? and source=?", (version, lane)
    ).fetchone()
    last, totals = (progress[0], json.loads(progress[1])) if progress else (0, {})
    if detectors:
        rows = source.execute(
            """select rowid,k,digest from curves
            where rowid>? and origin='rolling' order by rowid limit 64""",
            (last,),
        ).fetchall()
    else:
        rows = source.execute(
            """select serial,k,digest from measured where mission='kepler'
            and version=? and serial>? order by serial limit 512""",
            (shadow, last),
        ).fetchall()
    if not rows:
        return False
    pending = []
    for serial, k, digest in rows:
        if detectors and last and serial > last + 1:
            totals["gaps"] = totals.get("gaps", 0) + serial - last - 1
        last = serial
        if not eligible(index, k, reserved):
            continue
        try:
            if not detectors:
                leads = shadow_lead(source, shadow, serial, k, digest)
                totals["reviewed"] = totals.get("reviewed", 0) + 1
                if not leads:
                    continue
            verified = observed(index, k, digest)
            if not verified:
                totals["unverified"] = totals.get("unverified", 0) + 1
                continue
            key, result = verified
            if detectors:
                row = source.execute(
                    "select data from curves where rowid=? and digest=?",
                    (serial, digest),
                ).fetchone()
                if not row:
                    totals["expired"] = totals.get("expired", 0) + 1
                    continue
                leads, counts = replay(k, digest, row[0], result, detectors)
                for label, n in counts.items():
                    totals[label] = totals.get(label, 0) + n
            for channel, period, measurement in leads:
                record = dict(
                    kic=k,
                    channel=channel,
                    period=period,
                    sha256=digest,
                    screen=key,
                    url=result["url"],
                    version=version,
                    measurement=measurement,
                    screen_status=result["status"],
                    screen_period=result.get("period"),
                )
                pending.append(
                    (
                        version,
                        k,
                        digest,
                        channel,
                        utc(),
                        period,
                        json.dumps(record, allow_nan=False),
                    )
                )
        except (ArithmeticError, ValueError, IndexError, zlib.error) as exc:
            totals["errors"] = totals.get("errors", 0) + 1
            print(lane, serial, str(exc)[:140], flush=True)
        if detectors:
            break
    with db:
        db.executemany("insert or ignore into leads values(?,?,?,?,?,?,?)", pending)
        db.execute(
            "insert or replace into progress values(?,?,?,?)",
            (version, lane, last, json.dumps(totals)),
        )
    return True


def spare():
    raw = subprocess.check_output(
        [
            "nvidia-smi",
            "-i",
            "0",
            "--query-gpu=temperature.gpu,utilization.gpu",
            "--format=csv,noheader,nounits",
        ],
        text=True,
        timeout=8,
    )
    temp, busy = map(float, raw.strip().split(","))
    return temp < 75 and busy < 85


def run():
    guard = store.lock(NAME)
    narrow, wide, wide_hash = timing_trial.evaluators()
    with (
        closing(store.database(NAME)) as db,
        closing(store.read(store.DB)) as index,
        closing(store.read(store.path("analysis"))) as source,
        closing(store.read(store.path("kepler"))) as cache,
    ):
        version, shadow = initialize(db, source, wide_hash)
        refresh = publish = check = 0
        while guard:
            now = time.monotonic()
            if now >= refresh:
                reserved = reserved_gaia(index)
                refresh = now + 30
            if not store.writable() or store.used(db) > store.LIMITS[NAME] * 0.96:
                state = "Paused for storage"
                delay = 300
            else:
                imported = advance(db, index, source, version, shadow, reserved)
                if now >= check:
                    available = spare()
                    check = now + 6
                if available:
                    ran = advance(
                        db, index, cache, version, shadow, reserved, (narrow, wide)
                    )
                    state = "Scanning" if ran else "Caught up"
                else:
                    state = "Waiting for GPU headroom"
                delay = 0.5 if imported or (available and ran) else 10
            if now >= publish or delay > 1:
                counts = {
                    s: json.loads(data)
                    for s, data in db.execute(
                        "select source,totals from progress where version=?", (version,)
                    )
                }
                store.status(
                    NAME,
                    state,
                    version=version,
                    counts=counts,
                    used=store.used(db),
                    promoted=False,
                )
                publish = now + 10
            time.sleep(delay)


if __name__ == "__main__":
    run()
