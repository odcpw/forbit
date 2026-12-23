"""Reproduce a finished study in a separate workspace using its pinned public products."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import experiment as study
from timing import retrieve


def replay(cache, fetch):
    # Neither the original working directory nor its consumption record is required.
    key, locked = study.read_lock()
    published = HERE / "results.json"
    recorded = study.load(published)
    # The registered scorer returns (numerator, denominator) tuples.
    # Compare serialized measurements so the JSON list representation is exact.
    recalculated = study.summary(locked, recorded["rows"])
    study.require(
        key == recorded["coverage"]
        and study.digest(recalculated) == study.digest(recorded["summary"]),
        "recount mismatch",
    )
    print("Verified public summary", study.digest(recalculated))
    if cache is None:
        study.require(not fetch, "Specify a separate cache to download products")
        return
    cache.mkdir(mode=0o700, parents=True, exist_ok=True)
    raw = cache / "fits"
    raw.mkdir(mode=0o700, exist_ok=True)
    if fetch and (cache / "reservation.json").exists():
        raise ValueError("Use a separate cache for downloads.")
    jobs = []
    for row, meta in zip(study.roster(), locked["rows"], strict=True):
        for name, v in zip(row["products"], meta["visits"], strict=True):
            path = raw / name
            if "sha256" not in v:
                study.require(
                    not path.exists(), "A previously missing visit must stay missing"
                )
                continue
            if not path.exists():
                jobs.append((cache, (v["sector"], f"{row['tic']:016d}", name)))
            else:
                study.require(
                    study.sha(path.read_bytes()) == v["sha256"],
                    f"Changed product {name}",
                )
    if jobs:
        if not fetch:
            raise SystemExit(
                f"{len(jobs)} products absent. Supply --fetch to download from MAST public storage."
            )
        study.require(
            shutil.disk_usage(cache).free > 2**30 + len(jobs) * 2500000,
            "Insufficient disk space",
        )
        with ThreadPoolExecutor(4) as pool:
            if None in list(pool.map(retrieve, jobs)):
                raise SystemExit(
                    "Archive incomplete. Run again to retry missing products."
                )
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "fits").symlink_to(raw.resolve(), target_is_directory=True)
        study.lock(work)
        # Recreate the original serialization only inside temporary storage.
        # The published lock must still match exactly before reading the data.
        study.require(
            (work / "coverage.json").read_bytes()
            == (HERE / "coverage.json").read_bytes(),
            "coverage changed",
        )
        study.reveal(work)
        raw_result = (work / "results.json").read_bytes()
        study.require(raw_result == published.read_bytes(), "byte replay mismatch")
        print("Verified byte-for-byte replay", study.sha(raw_result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "cache",
        nargs="?",
        type=Path,
        help="cache with fits/ to replay, omit for offline recount",
    )
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="download missing public light curves, under 1 GiB in total",
    )
    args = parser.parse_args()
    replay(args.cache, args.fetch)
