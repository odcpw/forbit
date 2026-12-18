"""Apply frozen forecasts to visit times, then test once on opaque measurements."""

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from contrast import decide, design


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, sort_keys=True, allow_nan=False, separators=(",", ":"))
        f.write("\n")


def versions():
    files = [
        "reserve.py",
        "custody.py",
        "visits.py",
        "contrast.py",
        "report.py",
        "Protocol.md",
        "../blind/seal.json",
        "../blind/lock.json",
        "../blind/clocks.py",
        "../blind/ambiguity.py",
        "../blind/enroll.py",
        "../blind/prepare.py",
        "../../round-eight/transfer/spoc.py",
    ]
    return {p: sha(HERE / p) for p in files}


def require(cond, what):
    if not cond:
        raise ValueError(what)


def validate():
    lock = load(HERE / "lock.json")
    require(versions() == lock["sources"], "software drift")
    return lock


def verify(w, stage):
    lock = validate()
    doc = load(HERE / "schedule.json")
    for k in ["times", "requests", "forecasts"]:
        require(sha(w / (k + ".json")) == doc[k], "changed " + k)
    require(doc["lock"] == sha(HERE / "lock.json"), "lock mismatch")
    requests, forecasts = [load(w / (k + ".json")) for k in ["requests", "forecasts"]]
    require(
        requests.keys() == forecasts.keys() and len(requests) == lock["tasks"], "roster"
    )
    if stage == "score":
        require(sha(w / "flux.json") == doc["flux"], "flux assignment")
        require(
            sha(HERE / "schedule.json") == load(HERE / "choice.json")["schedule"],
            "schedule",
        )
        require(
            sha(w / "designs.json") == load(HERE / "choice.json")["designs"], "choices"
        )
    return requests, forecasts


def arrays(w, label):
    files = load(w / (label + ".json"))
    for k, h in files.items():
        require(re.fullmatch("[a-f0-9]{64}", k), "token format")
        if h is None:
            yield k, None
            continue
        path = w / label / (k + ".npy")
        require(sha(path) == h, label + " input")
        x = np.load(path, allow_pickle=False)
        require(x.ndim == 1 and np.isfinite(x).all(), "invalid input")
        yield k, x


def run(w, stage):
    requests, forecasts = verify(w, stage)
    times = dict(arrays(w, "times"))
    require(set(times) == {t for tags in requests.values() for t in tags}, "times")
    if stage == "score":
        designs = load(w / "designs.json")
        flux = dict(arrays(w, "flux"))
        require(
            set(flux) == set(times) and designs.keys() == requests.keys(),
            "measurement coverage",
        )
    out = {}
    for k, tags in requests.items():
        require(len(tags) in (1, 2), "unexpected visits")
        proposal = forecasts[k]
        out[k] = []
        for i, tag in enumerate(tags):
            t = times[tag]
            if stage == "score":
                y = flux[tag]
                require(
                    (y is None and t is None)
                    or (
                        y is not None
                        and t is not None
                        and len(y) == len(t)
                        and min(y) > 0
                    ),
                    "flux/time mismatch",
                )
            record = {}
            for name in ("nominal", "robust") if i == 0 else ("robust",):
                if stage == "plan":
                    value = (
                        design(t, proposal, name == "robust") if t is not None else None
                    )
                    record[name] = value[0] if value else None
                else:
                    info = designs[k][i][name]
                    record[name] = (
                        decide(t, y, proposal, name == "robust", info)
                        if t is not None
                        else None
                    )
            out[k].append(record)
    file = w / ("designs.json" if stage == "plan" else "scores.json")
    save(file, out)
    print(stage, len(out), sha(file))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("plan", "score"))
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    run(args.folder, args.stage)
