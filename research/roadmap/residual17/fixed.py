"""Run the frozen station checks at the new early periods, without a second search."""

import io
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "detuning")]
import restart

from retired import PANELS, digest, read, require

vet = restart.predict.prior
experiment = vet.score_rivals.experiment


def holds(t, depth, q, trial, result):
    fit = result["fit"]
    if result["flags"] or not fit or not fit["extra"]:
        return {}
    import coverage_guard
    import ephemeris
    import noiseguard
    import parity
    import physical_fit
    import shortguard

    for a in (t, depth, q):
        a.flags.writeable = False
    args = t, depth, q, trial, fit
    checks = {
        k: mod.assess(*args)
        for k, mod in zip(vet.TESTS[:3], (shortguard, parity, noiseguard), strict=True)
    }
    checks.update(
        ephemeris=ephemeris.assess(*args),
        coverage=coverage_guard.assess(*args),
        physical=physical_fit.assess(*args, checks),
    )
    require(list(checks) == list(vet.TESTS), "challenge order")
    return {k: v["hold"] for k, v in checks.items()}


def replay(folder, token, task):
    expected, candidate, incumbent = task
    require(re.fullmatch("[0-9a-f]{64}", token), "bad token")
    data = (folder / (token + ".npz")).read_bytes()
    require(digest(data) == expected, "photometry")
    raw, t, depth, q = experiment.inputs(io.BytesIO(data))
    before = experiment.fixed_check(raw, t, depth, q, incumbent)
    new = dict(candidate, snr=experiment.fixed_snr(raw[:, raw[4] <= 11], candidate))
    after = experiment.fixed_check(raw, t, depth, q, new)
    return {
        "incumbent": before,
        "decision": after,
        "clock": new,
        "holds": holds(t, depth, q, new, after),
    }


def run(root, station):
    restart.verify()
    vet.check(station)
    sys.path.insert(0, str(station / "station"))
    output = {}
    for name in PANELS:
        folder = root / name
        tasks = read(folder / "changes.json")
        with restart.settings(restart.model, Events=restart.Events):
            output[name] = {k: replay(folder, k, task) for k, task in tasks.items()}
        print(name, len(output[name]), flush=True)
    restart.verify()
    vet.check(station)
    with (root / "output.json").open("x") as f:
        json.dump(output, f, sort_keys=True, allow_nan=False)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
