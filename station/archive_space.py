"""Admission policy for persistent evidence downloads, separate from the rolling cache."""

import shutil
import subprocess

GIB = 2**30
ARCHIVE_LIMIT = 220 * GIB
FREE_FLOOR = 120 * GIB


def permits_download(used, free):
    # Leave a GiB of headroom on both sides between periodic measurements.
    return min(ARCHIVE_LIMIT - used, free - FREE_FLOOR) >= GIB


def archive_has_room(root):
    used = int(subprocess.check_output(["du", "-sb", str(root)]).split()[0])
    return permits_download(used, shutil.disk_usage(root).free)
