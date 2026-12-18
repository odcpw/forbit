"""Station runner for a single additional long-period proposal. Two separate runs."""

import io
import re
import sys
from pathlib import Path
from types import FunctionType, SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "detuning")]
import restart

from make import checked, digest, read, require, sources, write

vet = restart.predict.prior
experiment = vet.score_rivals.experiment


def background(t, f):
    """OLS prediction from the union of the two side bands, via prefix sums."""
    u = t - t[0]
    a, b, c, d = np.searchsorted(
        u, u[None, :] + np.array([[-1.5], [-0.5], [0.5], [1.5]])
    )
    good = (b - a >= 8) & (d - c >= 8)
    v = f - 1

    def sums(z):
        p = np.r_[0.0, np.cumsum(z)]
        return (p[b] - p[a]) + (p[d] - p[c])

    n = b - a + d - c
    x = sums(u) - n * u
    xx = sums(u * u) - 2 * u * x - n * u * u
    y = sums(v)
    xy = sums(v * u) - y * u
    den = n * xx - x * x
    require(np.all(den[good] > 0), "singular background")
    return f - np.divide(xx * y - x * xy, den, out=np.zeros_like(f), where=good)


def refine(train, peaks, long):
    # The archived refitter always requests a holdout summary after choosing
    # the clock. The early packet has zero holdout rows. Define only that
    # missing summary, leaving the Astropy fits and training events intact.
    import gpu
    import transit

    def events(data, *args):
        return transit.events(data, *args) if data.shape[1] else []

    obj = SimpleNamespace(
        PARAMS=transit.PARAMS, events=events, estimate=transit.estimate
    )
    fit = FunctionType(gpu.refine.__code__, dict(gpu.refine.__globals__, transit=obj))
    return fit(train, peaks, long)


def expanded(train, t, y, q, peaks):
    trials = refine(train, peaks, True)["refits"]
    fits, winners, _, _ = experiment.select(train, t, y, q, trials)
    return fits[winners[1]]


def choose(data):
    import gpu

    train, t, y, q = data
    require(np.all(q <= 11) and np.all(train[4] <= 11), "late leakage")
    if train.shape[1] < 800 or np.ptp(train[0]) < 180:
        return None
    first = gpu.survey(train, 60, 300)[0]
    repeat = gpu.survey(train, 60, 300)[0]
    old = expanded(train, t, y, q, first)
    short = refine(train, gpu.survey(train)[0], False)["best"]
    alt = gpu.conditioned(train, dict(short, hours=24 * short["duration"]))
    use = short["snr"] >= 12 and alt.shape[1] >= 800 and np.ptp(alt[0]) >= 180
    new = old
    if use:
        for quarter in np.unique(alt[4]):
            keep = alt[4] == quarter
            alt[1, keep] = background(alt[0, keep], alt[1, keep])
        peaks = gpu.survey(alt, 60, 300)[0]
        new = expanded(alt, alt[0], (1 - alt[1]) * 1e6, alt[4], peaks)
    return {
        "repeat": bool(first == repeat),
        "used": bool(use),
        "clocks": [old, new],
        "span": [float(train[0, 0]), float(train[0, -1])],
    }


def assess(early, late, record):
    import transit

    require(np.all(late[3] > 11) and np.all(early[3] <= 11), "partition")
    if record is None or late[0].shape[1] < 800 or np.ptp(late[0][0]) < 60:
        return None
    raw, t, y, q = [
        np.concatenate((a, b), axis=-1) for a, b in zip(early, late, strict=True)
    ]
    require(np.all(np.diff(raw[0]) > 0) and np.all(np.diff(t) > 0), "sample order")
    results = []
    for trial in record["clocks"]:
        f = dict(trial, snr=experiment.fixed_snr(early[0], trial))
        p, d, h = (f[k] for k in ("period", "duration", "epoch"))
        check = experiment.fixed_check(raw, t, y, q, f)
        events = transit.events(late[0], p, d, h)
        quiet = transit.events(late[0], p, d, h + 0.371 * p)
        off = transit.estimate(quiet)
        results.append(
            {
                "clear": bool(not check["flags"] and events),
                "events": len(events),
                "quiet": None
                if len(quiet) < 2 or off["snr"] is None
                else bool(off["snr"] > 5),
            }
        )
    return {"decisions": results, "end": float(raw[0, -1])}


def packet(folder, k, name, h):
    if h is None:
        return None
    data = (folder / name / (k + ".npz")).read_bytes()
    require(digest(data) == h, "photometry")
    return experiment.inputs(io.BytesIO(data))


def run(folder, station, stage):
    vet.check(station)
    restart.verify()
    sys.path.insert(0, str(station / "station"))
    design = read(HERE / "design.json")
    require(design["sources"] == sources(), "software lock")
    doc = read(HERE / "inputs.json")
    require(doc["design"] == digest((HERE / "design.json").read_bytes()), "design")
    keys = checked(folder / "early.json", doc["early"])
    require(len(keys) == 400, "roster")
    if stage == "choose":
        require(
            not (folder / "late").exists() and not (folder / "late.json").exists(),
            "late packet present",
        )
    elif stage == "assess":
        seal = read(HERE / "choices.json")
        require(
            seal["inputs"] == digest((HERE / "inputs.json").read_bytes()), "input chain"
        )
        late = checked(folder / "late.json", doc["late"])
        records = checked(folder / "choose.json", seal["choose"])
        require(keys.keys() == late.keys() == records.keys(), "stage assignment")
    else:
        raise ValueError("stage")
    out = {}
    for i, (token, h) in enumerate(sorted(keys.items()), 1):
        require(re.fullmatch("[0-9a-f]{64}", token), "token")
        data = packet(folder, token, "early", h)
        if data is None:
            out[token] = None
        elif stage == "choose":
            out[token] = choose(data)
        else:
            with restart.settings(restart.model, Events=restart.Events):
                out[token] = assess(
                    data, packet(folder, token, "late", late[token]), records[token]
                )
        if i % 25 == 0:
            print(stage, i, flush=True)
    vet.check(station)
    restart.verify()
    write(folder / (stage + ".json"), out)
    print(digest((folder / (stage + ".json")).read_bytes()), flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
