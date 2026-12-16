"""Archive fetch for the fixed subset, with content checks in collect.fetch."""

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "controls"))
from collect import fetch


def sample(root):
    lock = json.loads((HERE / "lock.json").read_bytes())
    raw = (root / "sample.json").read_bytes()
    if sha256(raw).hexdigest() != lock["input"]:
        raise ValueError("wrong sample")
    return json.loads(raw)["rows"]


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with ThreadPoolExecutor(3) as pool:
        for i, _ in enumerate(pool.map(lambda x: fetch(root, x), sample(root)), 1):
            print(i, flush=True)
