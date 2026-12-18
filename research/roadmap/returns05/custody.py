"""Private data path. Commitments and aggregate counts only leave the operator."""

import argparse
import hashlib
import hmac
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "blind")]
from prepare import inject
from spoc import retrieve

from reserve import BLIND, commitment, read
from visits import load, require, save, sha, validate, versions


def identity(prior, w):
    seal = load(BLIND / "seal.json")
    require(
        commitment(prior) == load(BLIND / "lock.json")
        and sha(prior / "answers.json") == seal["receipt"]["answers"]
        and sha(prior / "predictions.json") == seal["predictions"],
        "prior study",
    )
    rows = load(w / "early.json")
    require(len({i for i, *_ in rows}) == len(rows) == 227, "assignment")
    return {
        "sources": versions(),
        "forecasts": sha(w / "early.json"),
        "exposure": sha(w / "exposure.json"),
        "visits": sum(len(v) for _, v, _, _ in rows),
        "tasks": sum(len(m) for _, _, _, m in rows),
        "hosts": len(rows),
    }


def acquire(w):
    files = [v for _, visits, _, _ in load(w / "early.json") for v in visits]
    require(len({v[-1] for v in files}) == len(files), "duplicate visit")
    (w / "fits").mkdir(exist_ok=True)
    require(not (w / "acquisition.json").exists(), "closed")
    with ThreadPoolExecutor(3) as pool:
        rows = []
        for i, result in enumerate(pool.map(retrieve, ((w, v) for v in files)), 1):
            rows.append(result)
            if i % 25 == 0:
                print("Processed", i, flush=True)
    save(w / "acquisition.json", dict(zip((v[-1] for v in files), rows, strict=True)))
    print(len(rows), "planned", rows.count(None), "absent")


def put(folder, k, arr):
    if arr is None:
        return None
    path = folder / (k + ".npy")
    if path.exists():
        require(
            np.array_equal(np.load(path, allow_pickle=False), arr), "changed samples"
        )
    else:
        with path.open("xb") as fp:
            np.save(fp, arr, allow_pickle=False)
    return sha(path)


def prepare(prior, w):
    dest = w / "packet"
    for name in ("times", "flux"):
        (dest / name).mkdir(parents=True, exist_ok=True)
    key = (prior / "draw.bin").read_bytes()
    answers = load(prior / "answers.json")
    receipts = load(w / "acquisition.json")
    labels, times, flux, requests, forecasts = {}, {}, {}, {}, {}
    known = {r["key"]: r for r in load(prior / "labels.json")}
    for i, visits, origin, models in load(w / "early.json"):
        host, s, p, tokens = answers[i]
        require(len(tokens) == len(models), "assignments")
        arrays = []
        for sector, tic, name in visits:
            require(sector > s, "not a later sector")
            if receipts[name] is None:
                arrays.append(None)
                continue
            t, y = read(w / "fits" / name, sector, tic, receipts[name], "late")
            available = np.isfinite(y) & (y > 0)
            t, y = t[available] - origin, y[available]
            if len(t) < 7200:
                arrays.append(None)
                continue
            require(t[0] > 0 and abs(np.median(np.diff(t)) * 720 - 1) < 0.01, "cadence")
            curves = [y]
            if len(tokens) == 3:
                seed = hmac.new(
                    key, ("draw/" + host).encode(), hashlib.sha256
                ).hexdigest()
                period, dip, secondary = inject(t, np.random.default_rng(int(seed, 16)))
                require(p == period, "incorrect injection clock")
                curves.extend([y * (1 - dip), y * (1 - dip - secondary)])
            arrays.append((t, curves))
        group = "controls"
        if len(tokens) == 1:
            r = known[host]
            group = "cu7" if r["cu7"] else "short" if r["short"] else "main"
            p = r["period"]
        for j, (token, model) in enumerate(zip(tokens, models, strict=True)):
            requests[token] = []
            forecasts[token] = model
            for k, a in enumerate(arrays):
                code = hmac.new(
                    key, f"visit/{token}/{k}".encode(), hashlib.sha256
                ).hexdigest()
                requests[token].append(code)
                require(code not in times, "duplicate input")
                times[code] = put(dest / "times", code, None if a is None else a[0])
                flux[code] = put(dest / "flux", code, None if a is None else a[1][j])
        labels[str(i)] = [group, tokens, p]
    for k, allrows in (
        ("forecasts", forecasts),
        ("requests", requests),
        ("times", times),
        ("flux", flux),
    ):
        save(dest / (k + ".json"), allrows)
    save(w / "key.json", labels)
    save(HERE / "schedule.json", schedule(w))


def schedule(w):
    return {
        "lock": sha(HERE / "lock.json"),
        "key": sha(w / "key.json"),
        "receipts": sha(w / "acquisition.json"),
        **{
            k: sha(w / "packet" / (k + ".json"))
            for k in ("times", "flux", "requests", "forecasts")
        },
    }


def cards(packet):
    designs = load(packet / "designs.json")
    scores = load(packet / "scores.json")
    require(
        designs.keys() == scores.keys() == load(packet / "requests.json").keys(),
        "missing card",
    )
    return {token: [d, scores[token]] for token, d in designs.items()}


def reveal(w):
    from report import fingerprint

    dest = w / "packet"
    require(schedule(w) == load(HERE / "schedule.json"), "changed schedule")
    require(
        load(HERE / "choice.json")
        == {
            "schedule": sha(HERE / "schedule.json"),
            "designs": sha(dest / "designs.json"),
        },
        "choices",
    )
    remaining = cards(dest)
    require(
        load(HERE / "seal.json")
        == {
            "choice": sha(HERE / "choice.json"),
            "scores": sha(dest / "scores.json"),
            "cards": fingerprint(remaining.values()),
        },
        "seal",
    )
    forecasts = load(dest / "forecasts.json")
    rows = []
    for group, tokens, period in load(w / "key.json").values():
        cases = []
        for j, tok in enumerate(tokens):
            f = forecasts[tok]
            match = None
            if f and (group != "controls" or j > 0):
                match = [abs(m["period"] / period - 1) <= 0.01 for m in f["pair"]]
            cases.append({"match": match, "record": remaining.pop(tok)})
        rows.append({"group": group, "cases": cases})
    require(not remaining, "unused forecast")
    save(HERE / "votes.json", rows)
    save(
        HERE / "join.json",
        {"seal": sha(HERE / "seal.json"), "votes": sha(HERE / "votes.json")},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("freeze", "fetch", "packet", "reveal"))
    parser.add_argument("prior", type=Path)
    parser.add_argument("work", type=Path)
    a = parser.parse_args()
    if a.stage == "freeze":
        require(not (a.work / "fits").exists(), "already acquired")
        save(HERE / "lock.json", identity(a.prior, a.work))
    else:
        require(identity(a.prior, a.work) == validate(), "lock changed")
        if a.stage == "fetch":
            acquire(a.work)
        elif a.stage == "packet":
            prepare(a.prior, a.work)
        else:
            reveal(a.work)
