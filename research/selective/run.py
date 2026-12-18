"""One immutable prediction per host. The detector cannot see truth, queue or seed."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import islice
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import selective


def predict(item):
    return selective.decide(*item)


def bounded(stream, workers):
    # Generate in priority-independent, fixed order. Discard truth before
    # sending the photometry and proposal bank to any detector.
    inputs = ((key, (curves, periods)) for key, curves, periods, *_ in stream)
    with ProcessPoolExecutor(workers) as pool:
        while rows := list(islice(inputs, workers * 12)):
            for (key, _), result in zip(
                rows, pool.map(predict, [a for _, a in rows], chunksize=3), strict=True
            ):
                yield key, result


def forecasts(generator, seed, workers):
    results = {}
    changed = Counter()
    for key, (baseline, stacked, reason) in bounded(generator.hosts(seed), workers):
        results[key] = [baseline, stacked]
        changed[reason] += 1
    if len(results) != generator.QUEUES * generator.SIZE:
        raise ValueError("Incomplete predictions")
    return results, changed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["development", "predict"])
    parser.add_argument("work", type=Path)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = parser.parse_args()
    os.umask(0o077)
    if args.action == "development":
        import challenge

        seed = bytes.fromhex((HERE.parent / "joint/retired-seed.hex").read_text())
        results, changed = forecasts(challenge, seed, args.workers)
        print(
            json.dumps(
                dict(
                    retired=True,
                    reason=changed,
                    summary=challenge.evaluate(seed, results),
                ),
                indent=2,
                sort_keys=True,
            )
        )
        return
    import trial

    seed = (args.work / "seed").read_bytes()
    seals = {
        name: h
        for h, name in (
            s.split() for s in (HERE / "seals.sha256").read_text().splitlines()
        )
    }
    if sha256(seed).hexdigest() != seals["trial-seed"]:
        raise ValueError("Wrong draw")
    results, _ = forecasts(trial, seed, args.workers)
    raw = json.dumps(
        results, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()
    with (args.work / "predictions.json").open("xb") as handle:
        handle.write(raw)
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    main()
