"""Shared whole-archive admission checks, including research and rolling caches."""

import fcntl
import json
import shutil
import subprocess
import time

GIB = 2**30
ARCHIVE_LIMIT = 100 * GIB
FREE_FLOOR = 120 * GIB
# Space for transfers already in flight, journals and temporary cold-store copies.
HEADROOM = 4 * GIB
BULK_RESERVE = 2 * GIB
SAMPLE_SECONDS = 20


def permits_download(used, free, *, bulk=False):
    reserve = HEADROOM + (BULK_RESERVE if bulk else 0)
    return 0 <= used <= ARCHIVE_LIMIT - reserve and free >= FREE_FLOOR + reserve


def usage(root, *, fresh=False):
    """Share a short-lived measurement across workers. Never use a partial scan."""
    with (root / ".archive-usage").open("a+") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        f.seek(0)
        try:
            state = json.load(f)
            if (
                not fresh and 0 <= time.time() - state["stamp"] < SAMPLE_SECONDS
                and type(state["used"]) is int
                and state["used"] > 0
            ):
                return state["used"]
        except (ValueError, KeyError, TypeError):
            pass
        for attempt in range(2):
            try:
                # A file can rotate during du. Reject partial output and retry once.
                values = [
                    int(
                        subprocess.check_output(
                            ["du", option, "--", str(root)],
                            timeout=30,
                            stderr=subprocess.PIPE,
                        ).split()[0]
                    )
                    for option in ("-sb", "-sB1")
                ]
                break
            except subprocess.CalledProcessError:
                if attempt:
                    raise
        used = max(values)
        f.seek(0)
        f.truncate()
        json.dump(
            {
                "stamp": time.time(),
                "used": used,
                "apparent": values[0],
                "allocated": values[1],
            },
            f,
        )
        f.flush()
        return used


def archive_has_room(root, *, bulk=False):
    try:
        return permits_download(usage(root), shutil.disk_usage(root).free, bulk=bulk)
    except (OSError, ValueError, IndexError, subprocess.SubprocessError):
        return False
