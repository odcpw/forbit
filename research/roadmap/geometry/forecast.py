"""Select one two-to-one fit on early data. Only that fit sees later data."""

import argparse
import hashlib
import io
import json
import sys
import time
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from protocol import HERE, LOCK, check, restart, settings

# Load by path to avoid the unrelated Python standard library module.
spec = spec_from_file_location("eclipse_profile", HERE / "profile.py")
profile = module_from_spec(spec)
spec.loader.exec_module(profile)
prior = restart.predict.prior
SCALES = (1, 0.5, 2)


def proposals(refits):
    seen = set()
    for factor in SCALES:
        for idx, fit in enumerate(refits):
            p = fit["period"] * factor
            key = p, fit["epoch"], fit["duration"]
            if 60 <= p <= 300 and key not in seen:
                seen.add(key)
                yield (
                    idx,
                    factor,
                    dict(zip(("period", "epoch", "duration"), key, strict=True)),
                )


def choose(t, y, q, refits):
    early = q <= 11
    x, z, labels = t[early], y[early], q[early]
    best = None
    candidates = []
    for idx, factor, clock in proposals(refits):
        fit = profile.train(x, z, labels, clock)
        rank = fit["rank"]
        candidates.append([idx, factor, rank])
        if rank is not None and (best is None or rank > best[1]["rank"]):
            best = clock, fit
    if best is None:
        out = {"rank": None, "covered": False, "flag": False}
    else:
        out = profile.test(t, y, q, *best)
        if any(out[k] != v for k, v in best[1].items() if k not in ("covered", "flag")):
            raise ValueError("late fit changed early nomination")
    return {"candidates": candidates, "fit": out}


def measure(job):
    token, p, cost = restart.measure(job)
    if p is not None:
        start = time.perf_counter()
        raw = (job[0] / (token + ".npz")).read_bytes()
        if hashlib.sha256(raw).hexdigest() != job[2]:
            raise ValueError("observation changed")
        _, t, y, q = prior.score_rivals.experiment.inputs(io.BytesIO(raw))
        record = choose(t, y, q, p["refits"])
        json.dumps(record, allow_nan=False)
        p["rivals"]["geometry"] = record
        cost[-1] += time.perf_counter() - start
    return token, p, cost


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("packet", type=Path)
    parser.add_argument("station", type=Path)
    args = parser.parse_args()
    with settings(prior, LOCK=LOCK, check=check, measure=measure):
        prior.run(args.packet.resolve(), args.station.resolve())
