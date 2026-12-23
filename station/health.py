"""Read-only station probe and independent desktop alarm for a stopped search."""

import argparse
from datetime import datetime
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import tempfile
import time
from contextlib import closing


def snapshot():
    from archive_space import ARCHIVE_LIMIT, GIB, permits_download, usage

    root = Path(os.environ.get("FORBIT_HOME", Path.home() / ".local/share/forbit"))
    s = root / "station"
    used = usage(root)
    free = shutil.disk_usage(root).free
    states = {}
    faults = []
    for name in ("kepler", "prefetch", "vet", "orbits", "ztf", "confirm", "watch"):
        doc = json.loads((s / (name + ".json")).read_bytes())
        states[name] = doc
        if time.time() - datetime.fromisoformat(doc["utc"]).timestamp() > 180:
            faults.append(name)
    units = subprocess.check_output(
        [
            "systemctl",
            "--user",
            "list-units",
            "--all",
            "--plain",
            "--no-legend",
            "forbit*",
        ],
        text=True,
    )
    for line in units.splitlines():
        fields = line.split()
        if len(fields) >= 4 and (fields[2] == "failed" or fields[3] == "auto-restart"):
            faults.append(fields[0])
    with closing(
        sqlite3.connect((s / "index.db").as_uri() + "?mode=ro", uri=True, timeout=4)
    ) as c:
        warnings = []
        import model_check
        if not model_check.worker()["current"]:
            faults.append("investigate (loaded release mismatch)")
        try:
            progress = json.loads((s / "science-progress.json").read_bytes())
            age = time.time() - datetime.fromisoformat(progress["stamp"]).timestamp()
            if not 0 <= age < 1200:
                faults.append("progress (stale snapshot)")
            elif progress["models"].get("stalled"):
                faults.append("investigate (no delivery progress for 30 minutes)")
            elif not model_check.ready(progress["models"]):
                faults.append("investigate (delivery check)")
        except (OSError, ValueError, KeyError, TypeError):
            faults.append("progress (missing or invalid)")

        row = c.execute(
            "select error, unixepoch(success) from fresh_status where feed='SkyBoT'"
        ).fetchone()
        if row and row[0] and "Satellite calculation failed" in row[0]:
            warnings.append("SkyBoT limited to asteroid and comet matches")
        elif row and row[0] and time.time() - (row[1] or 0) > 7200:
            warnings.append("SkyBoT checks unavailable for over two hours")
        try:
            stamp = json.loads((s / "asteroids/status.json").read_bytes())["checked"]
            stale = not 0 <= time.time() - float(stamp) < 7200
        except (OSError, KeyError, TypeError, ValueError):
            stale = True
        if stale:
            warnings.append("No recent local asteroid check")
        queued = (
            c.execute(
                "select 1 from jobs where lane='kepler' and finished is null limit 1"
            ).fetchone()
            is not None
        )
    return {
        "used": round(used / GIB, 2),
        "limit": ARCHIVE_LIMIT // GIB,
        "free": round(free / GIB, 2),
        "storage": not permits_download(used, free, bulk=True)
        or free <= 140 * GIB
        or any("storage" in x["state"].lower() for x in states.values()),
        "faults": faults,
        "warnings": warnings,
        "queued": queued,
        "progress": [states["kepler"]["since"], states["kepler"]["done"]],
        "last": states["kepler"].get("last"),
    }


def assess(old, sample, now):
    state = old.copy()
    if sample is None:
        state["misses"] = old.get("misses", 0) + 1
        if state["misses"] < 2:
            return state, None
        status = "unreachable"
        message = "Two checks could not reach the observatory or read its health data."
    else:
        state["misses"] = 0
        if sample["progress"] != old.get("progress") or "changed" not in old:
            state["changed"] = now
        state["progress"] = sample["progress"]
        sizes = f"Archive {sample['used']}/{sample['limit']} GiB. Drive free {sample['free']} GiB."
        if sample["storage"]:
            status = "storage"
            message = "Storage has paused part of the search. " + sizes
        elif sample["faults"]:
            status = "workers"
            message = (
                "Stale or failed workers include "
                + ", ".join(sample["faults"][:4])
                + "."
            )
        elif sample["queued"] and now - state["changed"] >= 1800:
            status = "stalled"
            message = (
                "Kepler has pending work and no completed screens for 30 minutes. "
                + sizes
            )
        elif sample["used"] >= sample["limit"] - 8:
            status = "capacity"
            message = "Approaching the archive intake threshold. " + sizes
        elif sample.get("warnings"):
            status = "catalogue-" + " / ".join(sample["warnings"])
            message = ". ".join(sample["warnings"]) + ". Unmatched alerts remain unresolved."
        elif not sample["queued"]:
            status = "complete"
            message = "Kepler has exhausted its current queue."
        else:
            status = "healthy"
            message = "The station is reachable and storage checks pass. " + sizes
    state["status"] = status
    notice = message if status != old.get("status", "healthy") else None
    return state, notice


def watch(host):
    folder = Path(os.getenv("XDG_STATE_HOME", Path.home() / ".local/state")) / "forbit"
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    file = folder / "health.json"
    old = json.loads(file.read_bytes()) if file.exists() else {}
    try:
        sample = json.loads(
            subprocess.check_output(
                [
                    "ssh",
                    "-oBatchMode=yes",
                    "-oStrictHostKeyChecking=yes",
                    "-oConnectTimeout=8",
                    host,
                    "cd ~/.local/opt/forbit && .venv/bin/python -B station/health.py",
                ],
                timeout=70,
                text=True,
            )
        )
    except (OSError, subprocess.SubprocessError, ValueError):
        sample = None
    state, message = assess(old, sample, time.time())
    if message:
        urgent = state["status"] in ("workers", "unreachable", "stalled", "storage")
        urgency = "critical" if urgent else "normal"
        subprocess.run(
            [
                "notify-send",
                "-a",
                "fOrbit",
                "-u",
                urgency,
                "fOrbit observatory",
                message,
            ],
            check=True,
            timeout=12,
        )
        print(message)
    with tempfile.NamedTemporaryFile(dir=folder, mode="w", delete=False) as tmp:
        json.dump(state, tmp)
    os.replace(tmp.name, file)
    print(json.dumps(dict(status=state.get("status"), sample=sample)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--watch", choices=("3090",))
    args = parser.parse_args()
    if args.watch:
        watch(args.watch)
    else:
        print(json.dumps(snapshot()))
