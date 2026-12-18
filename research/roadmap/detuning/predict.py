"""One anonymous input per call. Keep the sealed incumbent forecasts intact."""

import argparse
import hashlib
import io
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE),
    str(HERE.parent / "uncertainty"),
    str(HERE.parent / "rivals"),
]
import score_uncertainty as prior
from trial import LOCK, check, settings

baseline = prior.measure


def evaluate(job, p):
    import coupled
    import ratio
    import slip

    raw = (job[0] / (job[1] + ".npz")).read_bytes()
    if hashlib.sha256(raw).hexdigest() != job[2]:
        raise ValueError("changed observation")
    _, t, y, q = prior.score_rivals.experiment.inputs(io.BytesIO(raw))
    for arr in (t, y, q):
        arr.flags.writeable = False
    j = p["winners"][1]
    fit = p["outcomes"][str(j)]["fit"]
    old = p["rivals"]
    args = t, y, q, p["refits"][j], fit, old
    before = json.dumps(p, sort_keys=True)
    out = {"slip": slip.assess(*args)}
    if fit["n"] == 2 or old["coverage"]["hold"] or old["ephemeris"]["hold"]:
        out["coupled"] = coupled.assess(*args)
    if fit["n"] == 2:
        out["ratio"] = ratio.assess(*args)
    if before != json.dumps(p, sort_keys=True):
        raise ValueError("changed incumbent")
    json.dumps(out, allow_nan=False)
    return out


def measure(job):
    token, p, cost = baseline(job)
    if p and p["rivals"]:
        start = time.perf_counter()
        p["rivals"].update(evaluate(job, p))
        # The legacy cost field now includes all follow-up uncertainty work.
        cost[-1] += time.perf_counter() - start
    return token, p, cost


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("packet", type=Path)
    parser.add_argument("station", type=Path)
    args = parser.parse_args()
    with settings(prior, LOCK=LOCK, check=check, measure=measure):
        prior.run(args.packet.resolve(), args.station.resolve())
