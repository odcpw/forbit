"""Exploratory transfer to Round 10. Compare the raw joint pair and its early timing refit."""

import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TRIAL = HERE.parent / "trial"
sys.path[:0] = [str(HERE), str(TRIAL), str(HERE.parents[1] / "round-nine/trial")]
from common9 import digest, load, require, save, sha
from frozen import N, methods, seal
from ledger import private
from orbit import events, fit
from study import encode


def refine(t, y, pair):
    """Use the original timing grid, precision and fallback for each clock separately."""
    fitted = []
    for i, clock in enumerate(pair):
        model = fit(list(events(t, y, clock, pair[1 - i])))
        if model is None:
            fitted.append(None)
        else:
            fitted.append(list(map(float, encode(clock, model)[:2])))
    return fitted


def stamp(votes, hashes):
    return {
        "search": digest(votes),
        "timing": digest(hashes),
        "sources": {
            name: sha((HERE / name).read_bytes())
            for name in ("transfer.py", "study.py", "orbit.py", "ledger.py")
        },
    }


def measure(folder):
    private(folder)
    lock = load(folder / "lock.json")
    cases = load(folder / "cases.json")
    pred = load(folder / "predictions.json")
    votes = load(folder / "seal.json")
    require(
        lock == load(TRIAL / "lock.json")
        and lock["methods"] == methods()
        and digest(cases) == lock["cases"]
        and len(cases) == 4 * N
        and set(cases) == set(pred)
        and votes == seal(lock, pred),
        "search commitment mismatch",
    )
    out = {}
    for tag, (pair, _, _) in pred.items():
        if not pair:
            continue
        path = folder / "inputs" / (tag + ".npz")
        require(sha(path.read_bytes()) == cases[tag], "observation drift")
        with np.load(path, allow_pickle=False) as f:
            out[tag] = refine(f["t"], f["y"], pair)
    save(folder / "timing-private.json", out)
    save(
        folder / "timing-seal.json",
        stamp(votes, {k: digest(v) for k, v in out.items()}),
    )


def tally(raw, changes, truth):
    from results import hit

    require(len(changes) == len(raw), "pair mismatch")
    clocks = [
        ([*v, c[2]] if v is not None else c) for c, v in zip(raw, changes, strict=True)
    ]
    narrow = [(p, h, 10 / 1440) for p, h, _ in truth]
    return [[hit(x, target) for x in (raw, clocks)] for target in (truth, narrow)]


def evaluate(source=None):
    from record10 import EMPTY, report

    report(TRIAL)
    public = source is None
    rows = (
        []
        if not public
        else [json.loads(s) for s in (HERE / "timing.jsonl").read_text().splitlines()]
    )
    hashes = {}
    totals = []
    fits = [0, 0, 0]
    for i, line in enumerate((TRIAL / "decisions.jsonl").read_text().splitlines()):
        (_, _, truth, tags), events0 = json.loads(line)
        if not public:
            controls = [digest(source[k]) if k in source else None for k in tags[1:]]
            rows.append([source.get(tags[0], []), *controls])
        changes = rows[i][0]
        raw = events0[0][0]
        if raw:
            hashes[tags[0]] = digest(changes)
            fits[sum(v is not None for v in changes)] += 1
        totals.append(tally(raw, changes, truth))
        for tag, event, value in zip(tags[1:], events0[1:], rows[i][1:], strict=True):
            require((event[0] == EMPTY) == (value is None), "control mismatch")
            if value is not None:
                hashes[tag] = value
    require(
        len(rows) == len(totals) == N
        and (public or set(hashes) == set(source))
        and stamp(load(TRIAL / "seal.json"), hashes) == load(HERE / "timing-seal.json"),
        "timing commitment mismatch",
    )
    result = {
        "hosts": N,
        "proposals_by_fitted_clocks": fits,
        "production_eligible": False,
    }
    for name, data in zip(
        ("half_duration", "five_minutes"),
        np.asarray(totals).transpose(1, 2, 0),
        strict=True,
    ):
        a, b = data
        result[name] = {
            "raw": int(a.sum()),
            "early": int(b.sum()),
            "gains": int(sum(~a & b)),
            "losses": int(sum(a & ~b)),
        }
    return rows, result


if __name__ == "__main__":
    os.umask(0o077)
    if len(sys.argv) == 1:
        require(evaluate()[1] == load(HERE / "timing-result.json"), "changed transfer")
        print("Verified the exploratory two-sector timing transfer.")
    elif len(sys.argv) == 3 and sys.argv[1] == "fit":
        measure(Path(sys.argv[2]))
    elif len(sys.argv) == 3 and sys.argv[1] == "reveal":
        root = Path(sys.argv[2])
        private(root)
        data, counts = evaluate(load(root / "timing-private.json"))
        with (root / "timing.jsonl").open("x") as f:
            for row in data:
                print(json.dumps(row, separators=(",", ":")), file=f)
        save(root / "timing-result.json", counts)
        print(counts)
    else:
        raise SystemExit("transfer.py [fit|reveal private-directory]")
