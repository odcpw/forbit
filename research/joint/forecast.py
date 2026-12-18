"""Bind a complete pair of synthetic predictions without revealing outcomes."""

import hashlib
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import challenge
import clocks


def predict(streams, bank):
    first, joint = clocks.compare(streams, bank)
    return [clocks.prediction(first), clocks.prediction(joint)]


def main(directory):
    os.umask(0o077)
    seed = (directory / "seed").read_bytes()
    expected = (HERE / "seals.sha256").read_text().split()[0]
    if hashlib.sha256(seed).hexdigest() != expected:
        raise ValueError("Wrong draw")
    results = {}
    for key, streams, bank, _ in challenge.hosts(seed):
        results[key] = predict(streams, bank)
    if len(results) != challenge.SIZE * challenge.QUEUES:
        raise ValueError("Incomplete draw")
    output = json.dumps(
        results, allow_nan=False, separators=(",", ":"), sort_keys=True
    ).encode()
    with (directory / "predictions.json").open("xb") as handle:
        handle.write(output)
    print(hashlib.sha256(output).hexdigest())


if __name__ == "__main__":
    main(Path(sys.argv[1]))
