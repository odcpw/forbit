"""One locked LRc03 run. Each stage is exclusive. Replays get a scratch directory."""

import json
import platform
import random
import secrets
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import astropy
import numpy as np
import scipy
from scipy.stats import beta, binom, binomtest

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "adaptive")]
import enroll as en
from power import authorize, digest, require
from standalone import votes

OUT = HERE / "result"
WORK = en.CACHE / "sealed"
METHODS = ("separated", "guarded")


def load(path):
    return json.loads(path.read_bytes())


def write(path, doc):
    with path.open("x") as f:
        json.dump(doc, f, allow_nan=False, separators=(",", ":"), sort_keys=True)
        f.write("\n")


def sha(p):
    return en.acquire.sha(p.read_bytes())


def seal():
    rows = load(HERE / "sources.json")
    hosts = [en.rid(r["file"]) for r in rows if r["status"] == "eligible"]
    gate = authorize(en.PLAN, {"hosts": hosts}, en.SPENT)
    require(
        gate["plan_sha256"]
        == "83ec3c444251d3761db4d2cb4a5bc34ac5e8e6aabe0941a76fc9f694076ba97f",
        "unregistered plan",
    )
    paths = [
        HERE / name
        for name in (
            "plan.json",
            "Protocol.md",
            "sources.json",
            "enroll.py",
            "trial.py",
        )
    ]
    paths += [HERE.parent / "power.py", HERE.parent / "adaptive/standalone.py"]
    paths += [
        en.PREV / name
        for name in (
            "recurrence.py",
            "estimator.py",
            "population.py",
            "acquire.py",
            "sources.json",
        )
    ]
    require(
        sha(HERE.parent / "adaptive/standalone.py")
        == "4bcac3c66e4ce348ae50a278f3af9b1853dbaa3d11ab0564d202f13f54a57b71",
        "scorer changed",
    )
    return dict(
        gate=gate,
        files={str(p.relative_to(HERE.parents[1])): sha(p) for p in paths},
        versions=[
            platform.python_version(),
            np.__version__,
            scipy.__version__,
            astropy.__version__,
        ],
    )


def generate(out, work, seed=None):
    # Recompute eligibility, order, hashes and prospective power before any labels.
    lock = seal()
    en.enroll()
    require(lock == seal(), "changed during verification")
    work.mkdir(mode=0o700, parents=True, exist_ok=False)
    out.mkdir(exist_ok=False)
    seed = seed or secrets.token_hex(32)
    rng = random.Random(seed)
    truth, cases = {}, {}
    for row in load(HERE / "sources.json"):
        if row["status"] != "eligible":
            continue
        path = en.CACHE / row["file"]
        require(sha(path) == row["sha256"], "source changed")
        scenes = en.population.scenes(
            rng.getrandbits(128), *en.population.extract(path)
        )
        tags = {}
        for kind in ("natural_single", "natural_pair"):
            name, arrays = next(scenes)
            require(kind == name, "unexpected simulation")
            tag = f"{rng.getrandbits(128):032x}"
            f = work / (tag + ".npz")
            np.savez(f, **arrays)
            cases[tag] = sha(f)
            tags[name] = tag
        truth[en.rid(row["file"])] = tags
    require(
        len(cases) == 2 * len(truth) == 2 * en.PLAN["samples"]["hosts"], "missing scene"
    )
    hidden = dict(seed=seed, labels=truth)
    write(work / "key.json", hidden)
    write(
        out / "manifest.json", dict(lock=lock, cases=cases, truth_sha256=digest(hidden))
    )


def score_one(task):
    path, expected = task
    require(sha(path) == expected, "scene changed")
    with np.load(path, allow_pickle=False) as scene:
        return votes(**scene)


def score(out, work):
    manifest = load(out / "manifest.json")
    require(manifest["lock"] == seal(), "lock changed")
    cases = manifest["cases"]
    require(len(cases) == 2 * en.PLAN["samples"]["hosts"], "incomplete challenge")
    tasks = [(work / (tag + ".npz"), expected) for tag, expected in cases.items()]
    with ProcessPoolExecutor(4) as pool:
        results = dict(zip(cases, pool.map(score_one, tasks, chunksize=8), strict=True))
    write(out / "decisions.json", dict(manifest=digest(manifest), results=results))


def summarize(out, hidden):
    manifest = load(out / "manifest.json")
    decisions = load(out / "decisions.json")
    require(
        digest(manifest) == decisions["manifest"] and seal() == manifest["lock"],
        "lock changed",
    )
    require(digest(hidden) == manifest["truth_sha256"], "label commitment mismatch")
    labels, results = hidden["labels"], decisions["results"]
    expected = {
        en.rid(r["file"])
        for r in load(HERE / "sources.json")
        if r["status"] == "eligible"
    }
    require(expected == set(labels), "missing host")
    tags = [tag for scenes in labels.values() for tag in scenes.values()]
    require(
        len(tags) == len(set(tags)) == 2 * len(expected)
        and set(tags) == set(results) == set(manifest["cases"]),
        "unmatched cases",
    )
    recovered = {m: set() for m in METHODS}
    singles = dict.fromkeys(METHODS, 0)
    for host, z in labels.items():
        single, pair = results[z["natural_single"]], results[z["natural_pair"]]
        for row in (single, pair):
            require(
                set(row) == set(METHODS) and all(type(x) is bool for x in row.values()),
                "invalid vote",
            )
        for m in METHODS:
            singles[m] += int(single[m])
            if pair[m] and not single[m]:
                recovered[m].add(host)
    n = len(labels)
    gain = len(recovered["guarded"] - recovered["separated"])
    loss = len(recovered["separated"] - recovered["guarded"])
    p = float(binom.sf(gain - 1, gain + loss, 0.5)) if gain + loss else 1.0
    risk = singles["guarded"]
    null = en.PLAN["tests"]["guarded_single"]["null"]
    tail = binomtest(risk, n, null, alternative="less").pvalue
    a = manifest["lock"]["gate"]["alpha_per_endpoint"]
    upper = 1.0 if risk == n else float(beta.ppf(1 - a, risk + 1, n - risk))
    return dict(
        decisions=digest(decisions),
        hosts=n,
        singles=singles,
        recovered={k: len(v) for k, v in recovered.items()},
        gains=gain,
        losses=loss,
        paired_p=p,
        single_p=float(tail),
        single_upper=upper,
        mechanism_passed=bool(gain > loss and p <= a and tail <= a),
        production_eligible=False,
    )


def reveal(out, work):
    key = load(work / "key.json")
    result = summarize(out, key)
    write(out / "reveal.json", key)
    write(out / "summary.json", result)
    print(json.dumps(result, indent=2))


def verify(refit=False):
    key = load(OUT / "reveal.json")
    require(summarize(OUT, key) == load(OUT / "summary.json"), "summary mismatch")
    if refit:
        with tempfile.TemporaryDirectory() as tmp:
            out, work = Path(tmp) / "out", Path(tmp) / "work"
            generate(out, work, key["seed"])
            score(out, work)
            reveal(out, work)
            for name in ("manifest", "decisions", "reveal", "summary"):
                file = name + ".json"
                require(sha(out / file) == sha(OUT / file), "replay changed " + file)
    print("LRc03 verified")


if __name__ == "__main__":
    (command,) = sys.argv[1:]
    if command in ("verify", "replay"):
        verify(command == "replay")
    else:
        {"generate": generate, "score": score, "reveal": reveal}[command](OUT, WORK)
