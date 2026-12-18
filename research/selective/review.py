"""Replay the frozen ranking on private development cohorts, outside all live queues."""

import argparse
from collections import Counter
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run
import store
import visits
import pair
import pixels
from archive_space import archive_has_room


def sources(root, label, extra):
    folder = root / "station/joint"
    if label == "historical":
        for key, curves, bank, _, checksum in visits.rows(
            folder / "measurements.sqlite"
        ):
            yield key, curves, bank
    elif label == "qlp":
        yield from pair.join(folder)
    elif label == "cutouts":
        payload = (folder / "pixels18.json").read_bytes()
        seals = {
            name: h
            for h, name in (
                s.split() for s in (HERE / "seals.sha256").read_text().splitlines()
            )
        }
        if store.sha(payload) != seals["pixel-roster"]:
            raise ValueError("Changed pilot")

        with store.snapshot(folder / "pixels18.sqlite") as db:
            yield from pixels.records(db, root, json.loads(payload), extra)


def review(root, label, workers):
    folder = root / "station/joint/selective18"
    path = folder / (label + ".json")
    extra = Counter()
    output = {}
    for key, (first, later, reason) in run.bounded(
        sources(root, label, extra), workers
    ):
        if key in output:
            raise ValueError("Duplicate host")
        output[key] = dict(original=first, selective=later, reason=reason)
    if label == "qlp":
        with store.snapshot(folder.parent / "qlp.sqlite") as db:
            if len(output) != pair.frames.verify(db)["targets"]:
                raise ValueError("Wait for the remaining Kepler measurements")
    if extra["missing"]:
        raise ValueError("Unfinished cutout acquisition")
    if not output:
        raise ValueError("No usable pairs")
    for other in ("historical", "cutouts", "qlp"):
        f = folder / (other + ".json")
        if (
            other != label
            and f.is_file()
            and set(json.loads(f.read_bytes())) & set(output)
        ):
            raise ValueError("Repeated station screen across cohorts")
    data = store.encoded(output).encode()
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError("Different replay. Preserve the original.")
    else:
        if len(data) > 4 * store.MIB or not archive_has_room(root, bulk=True):
            raise ValueError("Storage pressure")
        folder.mkdir(mode=0o700, exist_ok=True)
        with path.open("xb") as f:
            f.write(data)
    return dict(
        cohort=label,
        hosts=len(output),
        reasons=Counter(x["reason"] for x in output.values()),
        original=sum(x["original"][0] is not None for x in output.values()),
        selective=sum(x["selective"][0] is not None for x in output.values()),
        private_results_sha256=store.sha(data),
        extractions=extra,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort", choices=["historical", "cutouts", "qlp"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = parser.parse_args()
    root = args.root.resolve(strict=True)
    os.environ["FORBIT_HOME"] = str(root)
    os.umask(0o077)
    print(json.dumps(review(root, args.cohort, args.workers), sort_keys=True, indent=2))
