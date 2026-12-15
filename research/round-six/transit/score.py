"""Apply frozen single-scene votes. No access to a roster, labels or neighbouring scenes is needed."""

import hashlib
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "round-four/adaptive")]
from design import PER_RUN, RUNS, require
from standalone import votes
from validate import digest, files


def one(args):
    path, expected = args
    require(hashlib.sha256(path.read_bytes()).hexdigest() == expected, "input changed")
    with np.load(path, allow_pickle=False) as scene:
        decision = votes(**scene)
    require(
        set(decision) == {"separated", "guarded"}
        and all(type(v) is bool for v in decision.values()),
        "invalid vote",
    )
    return "".join(str(int(decision[m])) for m in ("separated", "guarded"))


def score(folder):
    lock = json.loads((folder / "lock.json").read_bytes())
    cases = json.loads((folder / "cases.json").read_bytes())
    require(
        files() == lock["files"] and digest(cases) == lock["cases"], "manifest mismatch"
    )
    require(
        len(cases) == 2 * PER_RUN * len(RUNS)
        and all(re.fullmatch("[a-f0-9]{32}", k) for k in cases),
        "incomplete case set",
    )
    path = folder / "decisions.json"
    require(
        not path.exists() and not (folder / "sealed.json").exists(), "already scored"
    )
    tasks = [(folder / "inputs" / (k + ".npz"), v) for k, v in cases.items()]
    with ProcessPoolExecutor(4) as pool:
        decisions = dict(zip(cases, pool.map(one, tasks, chunksize=8), strict=True))
    with path.open("x") as fp:
        json.dump(decisions, fp, sort_keys=True)
    with (folder / "sealed.json").open("x") as fp:
        json.dump(
            {"lock": digest(lock), "votes": digest(decisions)},
            fp,
            sort_keys=True,
            indent=2,
        )
        fp.write("\n")
    print("Committed anonymous decisions", len(decisions))


if __name__ == "__main__":
    score(Path(sys.argv[1]))
