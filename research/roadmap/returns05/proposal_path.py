"""Trace the closed early search. Only the final aggregate needs the stored labels."""

import itertools
import json
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import FunctionType

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "blind")]

import clocks

import contrast
import report
from visits import load, require, save, sha, validate


def methods():
    return {
        n: sha(HERE / n)
        for n in (
            "Proposals.md",
            "proposal_path.py",
            "lock.json",
            "join.json",
            "votes.json",
            "schedule.json",
        )
    }


def prepare(root, work, dest):
    from custody import identity, schedule

    require(
        identity(root, work) == validate()
        and schedule(work) == load(HERE / "schedule.json"),
        "pilot",
    )
    require(report.replay() == load(HERE / "report.json"), "closed counts")
    packet = dest / "curves"
    packet.mkdir(parents=True)
    tasks = load(root / "packet/tasks.json")
    require(
        sha(root / "packet/tasks.json")
        == load(HERE.parent / "blind/seal.json")["receipt"]["tasks"],
        "tasks",
    )
    old = load(root / "predictions.json")
    frozen = load(work / "packet/forecasts.json")
    expected = load(HERE / "votes.json")
    labels = []
    cases = []
    for (group, tokens, p), record in zip(
        load(work / "key.json").values(), expected, strict=True
    ):
        require(group == record["group"], "group")
        for j, (token, case) in enumerate(zip(tokens, record["cases"], strict=True)):
            src = root / "packet" / (token + ".npy")
            require(sha(src) == tasks[token], "archive")
            f = frozen[token]
            arm = (
                ("unchanged", "one_dip", "two_dips")[j]
                if group == "controls"
                else group
            )
            labels.append([arm, p])
            if arm != "unchanged":
                require(
                    [abs(m["period"] / p - 1) <= 0.01 for m in f["pair"]]
                    == case["match"],
                    "pair or reference",
                )
            shutil.copyfile(src, packet / f"{len(cases)}.npy")
            cases.append([tasks[token], old[token], f])
    require(len(cases) == 447, "case count")
    save(packet / "expected.json", cases)
    save(dest / "labels.json", labels)
    save(
        HERE / "path-lock.json",
        {
            "methods": methods(),
            "expected": sha(packet / "expected.json"),
            "labels": sha(dest / "labels.json"),
        },
    )


def local(p):
    return np.clip(p * (1 + np.arange(-20, 21) * 0.00025), 0.4, 10.0)


def trace(job):
    path, digest, old, expected = job
    require(sha(path) == digest, "changed input")
    calls = []
    maxima = []

    class Capture(clocks.BoxLeastSquares):
        def power(self, period, *args, **kwargs):
            result = super().power(period, *args, **kwargs)
            calls.append((period, result.power))
            return result

    # Redirect the class lookup only for this call, without modifying the original modules.
    propose = FunctionType(
        clocks.propose.__code__, dict(vars(clocks), BoxLeastSquares=Capture)
    )

    def record(t, y):
        for guess in propose(t, y):
            maxima.append(guess[0])
            yield guess

    replay = FunctionType(contrast.early.__code__, dict(vars(contrast), propose=record))
    require(replay(*np.load(path, allow_pickle=False), old) == expected, "early replay")
    grid, power = calls[0]
    peaks = []
    trials = []
    for i in np.argsort(-power, kind="stable"):
        p = grid[i]
        if any(abs(p / q - 1) < 0.015 for q in peaks):
            continue
        peaks.append(float(p))
        if len(peaks) <= 4:
            for ratio in clocks.RATIOS:
                center = p * ratio
                if 0.397 <= center <= 10.06 and all(
                    abs(center / q - 1) > 0.006 for q in trials
                ):
                    trials.append(float(center))
        if len(peaks) == 32:
            break
    require(
        len(peaks) == 32 and len(trials) == len(maxima) == len(calls) - 1, "peak trace"
    )
    for p, (tested, scores), m in zip(trials, calls[1:], maxima, strict=True):
        require(
            np.array_equal(local(p), tested) and tested[np.argmax(scores)] == m,
            "local optimum",
        )
    return [peaks, trials, maxima, old["bank"], [m["period"] for m in expected["pair"]]]


def replay(packet):
    lock = load(HERE / "path-lock.json")
    require(
        lock["methods"] == methods()
        and lock["expected"] == sha(packet / "expected.json"),
        "commitment",
    )
    validate()
    jobs = [
        (packet / f"{i}.npy", *case)
        for i, case in enumerate(load(packet / "expected.json"))
    ]
    with ProcessPoolExecutor(3) as pool:
        return list(pool.map(trace, jobs, chunksize=2))


def hits(path, reference):
    peaks, trials, maxima, bank, pair = path

    def points(values):
        return (abs(np.asarray(values)[:, None] / reference - 1) <= 0.01).any(axis=0)

    def windows(centers):
        # The matching interval is wider than any adjacent step, even at
        # the clipped ends. It suffices to check intersection of the ranges.
        lo = np.clip(np.asarray(centers) * 0.995, 0.4, 10.0)
        hi = np.clip(np.asarray(centers) * 1.005, 0.4, 10.0)
        return (
            (lo[:, None] / reference <= 1.01) & (hi[:, None] / reference >= 0.99)
        ).any(axis=0)

    result = {}
    for n in (4, 8, 16, 32):
        raw = np.multiply.outer(peaks[:n], clocks.RATIOS).ravel()
        result[f"peaks_{n}"] = windows(raw[(raw >= 0.397) & (raw <= 10.06)])
    result.update(
        scanned=windows(trials),
        maxima=points(maxima),
        fitted=points(bank),
        pair=points(pair),
        winner=points(pair[:1]),
    )
    chain = [
        "peaks_32",
        "peaks_16",
        "peaks_8",
        "peaks_4",
        "scanned",
        "maxima",
        "fitted",
        "pair",
        "winner",
    ]
    for a, b in itertools.pairwise(chain):
        require(not np.any(result[b] & ~result[a]), "non-nested stages")
    return result


def summarize(rows):
    periods = np.array([p for p, _ in rows])
    total = {}
    for i, (_, path) in enumerate(rows):
        for k, values in hits(path, periods).items():
            count = total.setdefault(k, [0, 0])
            count[0] += int(values[i])
            count[1] += int(values.sum()) - int(values[i])
    return {"hosts": len(rows), "counts": total}


def join(dest):
    lock = load(HERE / "path-lock.json")
    require(
        lock["methods"] == methods() and lock["labels"] == sha(dest / "labels.json"),
        "label commitment",
    )
    require(
        load(HERE / "path-seal.json")
        == {"lock": sha(HERE / "path-lock.json"), "paths": sha(dest / "paths.json")},
        "trace commitment",
    )
    groups = {"real": []}
    for (arm, p), path in zip(
        load(dest / "labels.json"), load(dest / "paths.json"), strict=True
    ):
        groups.setdefault(arm, []).append((p, path))
        if arm in ("main", "short", "cu7"):
            groups["real"].append((p, path))
    answer = {k: summarize(rows) for k, rows in groups.items()}
    for k, v in load(HERE / "ceiling.json").items():
        if k == "unchanged":
            continue
        p = v["proposals"]
        require(
            answer[k]["counts"]["pair"][0] == v["cases"] - p["neither"]
            and answer[k]["counts"]["winner"][0] == p["winner"] + p["both"],
            "published pair counts",
        )
    return answer


if __name__ == "__main__":
    stage = sys.argv[1]
    folder = Path(sys.argv[2])
    if stage == "prepare":
        prepare(Path(sys.argv[3]), Path(sys.argv[4]), folder)
    elif stage == "replay":
        print(json.dumps(replay(folder), allow_nan=False, separators=(",", ":")))
    elif stage == "seal":
        save(
            HERE / "path-seal.json",
            {"lock": sha(HERE / "path-lock.json"), "paths": sha(folder / "paths.json")},
        )
    elif stage == "join":
        print(json.dumps(join(folder), indent=2, sort_keys=True, allow_nan=False))
    else:
        raise ValueError("stage")
