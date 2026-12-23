"""Check the loaded worker, persisted comparisons and their delivery to the lab."""

import argparse
from contextlib import closing
import json
import os
import sqlite3
import subprocess
import time

import investigate as jobs
import shortlist
from common import DATA, DB, HERE, fb, sha, utc, write_json

START = DATA / "investigations" / "loaded.json"
LANES = ("Kepler", "Infrared", "benchmark")


def release():
    # Pin the worker's actual cache identities before its first task. Fetch
    # and validation code also affects the inputs, even on a cache miss.
    return fb.identity(
        dict(
            keys={lane: jobs.version(lane) for lane in LANES},
            driver={
                name: sha(HERE / name)
                for name in (
                    "model_check.py",
                    "lab.py",
                    "common.py",
                    "transit_check.py",
                )
            },
        )
    )


def run():
    boot = dict(
        pid=os.getpid(),
        invocation=os.environ["INVOCATION_ID"],
        version=release(),
        started=utc(),
    )
    START.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    write_json(START, boot)
    jobs.main()


def worker():
    try:
        loaded = json.loads(START.read_bytes())
        state = dict(
            line.split("=", 1)
            for line in subprocess.check_output(
                [
                    "systemctl",
                    "--user",
                    "show",
                    "forbit-investigate",
                    "-p",
                    "MainPID",
                    "-p",
                    "InvocationID",
                    "-p",
                    "ActiveState",
                ],
                timeout=5,
                text=True,
            ).splitlines()
        )
        ok = (
            state["ActiveState"] == "active"
            and int(state["MainPID"]) == loaded["pid"]
            and state["InvocationID"] == loaded["invocation"]
            and loaded["version"] == release()
        )
        return {"current": ok, "started": loaded["started"]}
    except (OSError, KeyError, TypeError, ValueError, subprocess.SubprocessError):
        return {"current": False, "started": None}


def delivery(c, packets):
    """One denominator per current Kepler target. Never equate a hold with failure to fit."""
    eligible = fitted = visible = stale = 0
    for target in shortlist.targets(c):
        k = target["kic"]
        gaia = shortlist.lookup(c, target).get("Gaia", {}).get("value")
        evidence = packets.get("KIC " + k, {})
        linked = evidence.get("models")
        if not gaia:
            stale += int(bool(linked))
            continue
        eligible += 1
        (run,) = c.execute(
            "select id from statistics where kic=? order by stamp desc limit 1", (k,)
        ).fetchone()
        inputs = jobs.model_inputs(run, target, gaia)
        model = jobs.lookup("Kepler", inputs)
        if model and model["inputs"] != inputs:
            raise ValueError("Mismatched fit inputs")
        fitted += int(bool(model))
        attached = bool(model and evidence.get("run") == run and linked == model)
        visible += int(attached)
        stale += int(bool(linked) and not attached)
    return dict(
        eligible=eligible,
        fitted=fitted,
        visible=visible,
        stale=stale,
        benchmark=bool(jobs.lookup("benchmark", {})),
        **worker(),
    )


def packets(c):
    rows = {}
    for target, key in c.execute(
        "select target,digest from lab_result where lane='Kepler'"
    ):
        report = fb.read(DATA / "lab" / (key + ".json"))
        if report["target"] != target or report["program"] != "Kepler":
            raise ValueError("Review target mismatch")
        rows[target] = report["evidence"]
    return rows


def ready(row):
    # Recovery can take many cycles. Require one end-to-end delivery when
    # work exists. Always report the entire backlog separately.
    return (
        row["current"]
        and row["benchmark"]
        and not row["stale"]
        and (not row["eligible"] or row["visible"] > 0)
    )


def verify(wait):
    deadline = time.monotonic() + wait
    while True:
        with closing(
            sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True, timeout=8)
        ) as c:
            c.execute("begin")
            row = delivery(c, packets(c))
        print(json.dumps(row), flush=True)
        if ready(row):
            return
        if time.monotonic() >= deadline:
            raise SystemExit(
                "Check the loaded worker, benchmark and current lab results"
            )
        time.sleep(min(10, max(0, deadline - time.monotonic())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true")
    parser.add_argument("--wait", type=int, default=0)
    args = parser.parse_args()
    if args.run:
        run()
    else:
        verify(args.wait)
