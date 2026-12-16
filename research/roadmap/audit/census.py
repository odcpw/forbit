"""17. Stream the retained Kepler ledger read-only. Output contains no target IDs."""

import hashlib
import json
import math
import re
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from datetime import UTC, datetime
from pathlib import Path

CUTOFF = "2026-12-16T08:33:00+00:00"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(doc):
    return hashlib.sha256(
        json.dumps(doc, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def evidence(folder, key):
    require(re.fullmatch("[0-9a-f]{64}", key), "invalid file digest")
    data = (Path(folder) / (key + ".json")).read_bytes()
    if not data:
        return None
    doc = json.loads(data)
    require(digest(doc) == key, "invalid document digest")
    return doc


def locate(r, queued):
    """Partition by programme and initial fit, with certainty strata separate."""
    snr = r.get("primary", {}).get("bls_snr")
    if snr is None:
        band = "missing"
    else:
        require(math.isfinite(snr), "invalid score")
        band = (
            "low"
            if snr < 8
            else "mid"
            if snr < 12
            else "high"
            if snr < 20
            else "extreme"
        )
    x, y = r.get("ra"), r.get("dec")
    valid = None not in (x, y) and 0 <= x < 360 and -90 <= y <= 90
    region = ("check" if math.floor(y) % 3 == 0 else "other") if valid else "unknown"
    cell = (math.floor(2 * x), math.floor(2 * y)) if valid else (0, 0)
    program = r.get("program", "legacy")
    require(program in ("deep", "hidden", "red", "long", "legacy"), "unknown programme")
    take_all = queued or band == "extreme" or not valid
    return (region, program, band, take_all), cell


def link(db, k, sid, c, lineage):
    """Only an exact screen -> run -> review link counts as observed."""
    job = db.execute(
        "select args, finished, attempts, error from jobs where lane='confirm' and key=?",
        (str(k),),
    ).fetchone()
    current = job and json.loads(job[0]).get("screen") == sid
    if current:
        c["job_current"] += 1
        c["job_attempts_counter"] += job[2]
        c["job_error_present"] += int(bool(job[3]))
    else:
        c["job_absent_or_replaced"] += 1
    name = "KIC " + str(k)
    match = None
    for rid, status, review in db.execute(
        "select id,status,review from records where source='kepler' and name=? and id<>?",
        (name, sid),
    ):
        cpu = evidence("../runs", rid)
        if cpu is None:
            c["empty_run_file"] += 1
            continue
        if cpu["params"].get("screen") != sid:
            continue
        require(
            match is None and int(cpu["params"]["kic"]) == int(k), "ambiguous CPU link"
        )
        require(
            cpu["result"]["status"] == status
            and bool(review) == (status == "Needs review"),
            "CPU status",
        )
        match = rid, review, status
    if not match:
        c["pending" if current and job[1] is None else "unlinked"] += 1
        return
    rid, review, status = match
    lineage.update(rid.encode())
    c["cpu"] += 1
    c["cpu_" + status] += 1
    if not review:
        return
    kinds = {}
    for kind, key, summary in db.execute(
        "select kind,digest,summary from checks where id=? and kind in ('pixel','tess')",
        (rid,),
    ):
        doc = evidence(".", key)
        require(
            doc
            and doc["run"] == rid
            and doc["kind"] == kind
            and doc["result"] == json.loads(summary),
            "follow-up identity",
        )
        lineage.update(key.encode())
        c[kind + "_record"] += 1
        result = doc["result"]
        if kind == "pixel":
            useful = bool(
                result.get("covered")
                and result.get("events", 0) > 0
                and result.get("offset") is not None
            )
        else:
            useful = bool(
                result.get("n", 0) > 0
                and result.get("depth") is not None
                and (result.get("error") or 0) > 0
            )
        kinds[kind] = useful
        c[kind + "_measured"] += int(useful)
    c["both_measured"] += int(len(kinds) == 2 and all(kinds.values()))
    c["statistics"] += int(
        bool(db.execute("select 1 from statistics where id=?", (rid,)).fetchone())
    )
    lab = db.execute(
        "select digest,state from lab_result where lane='Kepler' and target=?", (name,)
    ).fetchone()
    if lab:
        key, state = lab
        doc = evidence("lab", key)
        if doc and doc["evidence"].get("run") == rid:
            require(state == doc["disposition"], "lab mismatch")
            lineage.update(key.encode())
            c["lab_linked"] += 1
            c["lab_" + state] += 1
            c["lab_has_blockers"] += int(bool(doc["evidence"].get("blockers")))
            c["lab_delivery_disabled"] += int(
                doc["review"]["transmission"] == "disabled"
            )
            for (action,) in db.execute(
                "select action from expert_log where lane='Kepler' and target=? and digest=?",
                (name, key),
            ):
                c["manual_" + action] += 1
            return
    c["lab_missing_or_superseded"] += 1


def census(db):
    db.execute("pragma query_only=on")
    db.execute("begin")
    db.execute("select 1 from screens limit 1").fetchone()
    stamp = datetime.now(UTC).isoformat()
    groups = defaultdict(lambda: defaultdict(lambda: [0, 0, 0, 0]))
    paths = defaultdict(Counter)
    totals = Counter()
    lineage = hashlib.sha256()
    frame = hashlib.sha256()
    last = None
    for k, sid, queued, audit, trials, created, data in db.execute(
        "select kic,id,promoted,audit,trials,stamp,doc from screens where stamp<? order by kic",
        (CUTOFF,),
    ):
        doc = json.loads(data)
        r = doc["result"]
        require(
            last != k
            and digest(doc) == sid
            and int(r["kic"]) == int(k)
            and created == doc["created"],
            "bad screen",
        )
        last = k
        frame.update(sid.encode())
        require(
            bool(queued) == (r["status"] in ("Queued for review", "Audit queued"))
            and bool(audit) == (r["status"] == "Audit queued")
            and trials == r["trials"],
            "queue mismatch",
        )
        path = r.get("path", "unrecorded" if trials else "no fit")
        branch = "control" if audit else "science" if queued else "other"
        lane = branch + " / " + path
        c = paths[lane]
        searched = trials > 0
        masked = int("masked" in r)
        extended = int("extended" in r)
        clear = int(extended and not r["extended"]["flags"])
        require(path != "Masked" or masked, "masked path missing")
        key, cell = locate(r, queued)
        vector = [1, masked, extended, clear]
        row = groups[key][cell]
        for i, v in enumerate(vector):
            row[i] += v
        c.update(
            screens=1,
            searched=int(searched),
            period_trials=trials,
            primary=int("primary" in r),
            masked=masked,
            extended=extended,
            clear=clear,
        )
        if queued:
            link(db, k, sid, c, lineage)
    for c in paths.values():
        totals.update(c)
    require(
        sum(c["screens"] for lane, c in paths.items() if not lane.startswith("other /"))
        == totals["cpu"] + totals["pending"] + totals["unlinked"],
        "no CPU accounting",
    )
    manual = db.execute(
        "select count(*) from expert_log where lane='Kepler'"
    ).fetchone()[0]
    # Remove the cell coordinates. Any ordering independent of the sample is valid.
    # The random design operates on this published lexicographic list.
    strata = [
        {
            "region": a,
            "program": b,
            "score": d,
            "census": e,
            "cells": sorted(v.values()),
        }
        for (a, b, d, e), v in sorted(groups.items())
    ]
    return {
        "cutoff": CUTOFF,
        "snapshot": stamp,
        "screen_frame": frame.hexdigest(),
        "linked_evidence": lineage.hexdigest(),
        "manual_kepler_log_rows": manual,
        "paths": paths,
        "totals": totals,
        "strata": strata,
    }


if __name__ == "__main__":
    with closing(sqlite3.connect("file:index.db?mode=ro", uri=True)) as db:
        print(
            json.dumps(
                census(db), sort_keys=True, allow_nan=False, separators=(",", ":")
            )
        )
