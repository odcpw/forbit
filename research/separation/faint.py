"""Candidate utility for the expanded, timing-refined bank. Research only."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
from pathlib import Path
import secrets
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp, softmax
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "forward"), str(HERE.parent / "physical")]
import combine

prior, detect, require = combine.prior, combine.detect, combine.require
pop, rivals, clocks = prior.pop, detect.rivals, detect.clocks
N = combine.N
FEATURES = (
    "rank",
    "extra",
    "log_z",
    "log_cycles",
    "duty",
    "repeat",
    "coverage",
    "binary",
    "blend",
    "astrometry",
    "activity",
    "smooth",
    "phase_scan",
    "alternation",
    "rival",
)
CLASSES = ("faint_correct", "strong_correct", "wrong_period", "control")
UTILITY = (2.0, 1.0, 0.0, -1.0)
RIDGE = 4.0
ARMS = ("selective", "physics", "refined", "both", "utility")


def retired():
    seed = bytes.fromhex(
        json.loads((prior.HERE / "retired.json").read_bytes())["simulation"]
    )
    require(
        prior.digest(seed) == prior.commitments()["simulation-seed"],
        "training draw changed",
    )
    return seed


def features(first, later, bank, scores):
    """Rows and bank are produced upstream. Only observed data enter the features."""
    full = scores["expanded"]
    if full is None:
        return None
    extra = scores["physics"] is None
    search = detect.generate.augment(first, bank) if extra else bank
    options = clocks.compare([first], search)[0]
    lead = options[0]
    require(
        not lead["alternatives"] and lead["period"] == full[0], "candidate mismatch"
    )
    k, t = map(clocks.prepare, (first, later))
    visit = rivals.repeat(k, t, lead)
    terms = rivals.competing(k, t, lead, options, visit)
    stat = lead["diagnostics"]["K"]
    duty = lead["duration"] / lead["period"]
    # Cover eccentric secondaries while excluding neighbourhood of the primary.
    start = max(2 * duty, 0.1)
    phases = np.linspace(start, 1 - start, int(np.clip(2 / duty, 17, 257)))
    secondary = rivals.secondary(k, lead, phases, np.zeros(1), stat["depth"])[0]
    values = [
        full[1],
        float(extra),
        np.log1p(stat["z"]),
        np.log1p(stat["effective"]),
        np.log(duty),
        0.0 if visit is None else visit[0],
        float(visit is not None),
        terms["binary"],
        terms["blend"],
        float(stat["centroid"] is not None),
        terms["activity"],
        combine.compete.modulation(k, lead),
        logsumexp(secondary) - np.log(len(phases)),
        rivals.alternating(stat["alternating"]),
        terms["other period"],
    ]
    x = np.clip(values, -8.0, 8.0)
    require(np.isfinite(x).all() and len(x) == len(FEATURES), "invalid feature")
    return np.round(x, 8).tolist()


def observation(task):
    seed, i, saved = task
    key, bank, (first, later) = pop.observation(seed, i)
    if saved is None:
        scores = detect.forecast(first, later, bank)["scores"]
    else:
        require(saved[0] == key, "training identity")
        scores = saved[1]["scores"]
    return key, {a: scores[a] for a in ARMS[:-1]}, features(first, later, bank, scores)


def cohort(seed, workers, saved=None):
    with ProcessPoolExecutor(workers) as pool:
        tasks = ((seed, i, None if saved is None else saved[i]) for i in range(N))
        rows = list(pool.map(observation, tasks, chunksize=4))
    require(len(set(k for k, _, _ in rows)) == len(rows) == N, "incomplete cohort")
    return rows


def category(label, period):
    if label["kind"] != "target":
        return 3
    if not pop.base.score(label, period):
        return 2
    return 0 if label["faint"] else 1


def train(workers, path):
    seed = retired()
    raw = (
        path.read_bytes()
        if path
        else prior.encode(prior.predict(seed, "simulation", None, workers))
    )
    require(
        prior.digest(raw) == prior.commitments()["simulation-forecasts"],
        "retired forecasts",
    )
    data = cohort(seed, workers, json.loads(raw))
    X, y = [], []
    for i, (key, scores, x) in enumerate(data):
        if x is not None:
            name, _, truth, _, _ = pop.draw(seed, i)
            require(name == key, "retired identity")
            X.append(x)
            y.append(category(truth, scores["both"][0]))
    mean = np.mean(X, 0)
    sd = np.std(X, 0)
    require(np.min(sd) > 0, "constant feature")
    design = np.column_stack([np.ones(len(X)), (X - mean) / sd])
    labels = np.eye(4)[y]
    shape = (design.shape[1], 4)

    def loss(b):
        B = b.reshape(shape)
        logits = design @ B
        prob = softmax(logits, axis=1)
        value = np.sum(logsumexp(logits, axis=1) - np.sum(labels * logits, axis=1))
        grad = design.T @ (prob - labels)
        grad[1:] += RIDGE * B[1:]
        return value + RIDGE * np.sum(B[1:] ** 2) / 2, grad.ravel()

    fit = minimize(
        loss,
        np.zeros(np.prod(shape)),
        method="L-BFGS-B",
        jac=True,
        options=dict(ftol=1e-13, gtol=1e-7, maxiter=500),
    )
    require(fit.success and np.max(np.abs(fit.jac)) < 0.001, "unconverged training")
    return dict(
        features=FEATURES,
        classes=CLASSES,
        utility=UTILITY,
        ridge=RIDGE,
        training_counts=np.sum(labels, 0).astype(int).tolist(),
        mean=np.round(mean, 8).tolist(),
        sd=np.round(sd, 8).tolist(),
        coefficients=np.round(fit.x.reshape(shape), 6).tolist(),
    )


def utility(x, model):
    z = (np.asarray(x) - model["mean"]) / model["sd"]
    logits = np.r_[1.0, z] @ model["coefficients"]
    return round(float(softmax(logits) @ UTILITY), 8)


def predict(seed, workers, model):
    output = []
    for key, scores, x in cohort(seed, workers):
        scores["utility"] = (
            None if x is None else [scores["both"][0], utility(x, model)]
        )
        output.append([key, scores])
    return prior.encode(output)


def paired(a, b):
    pairs = combine.evaluate.paired(a, b)
    w, l = pairs["wins"], pairs["losses"]
    p = float(binom.sf(w - 1, w + l, 0.5)) if w + l else 1.0
    return dict(**pairs, one_sided=p)


def report(data):
    harms = (*combine.evaluate.HARM, "empty")
    protect = combine.evaluate.PROTECT
    counts = {a: Counter(dict.fromkeys(("correct", *harms, *protect), 0)) for a in ARMS}
    outcomes = {a: [] for a in ARMS}
    faint = {a: [] for a in ARMS}
    require(len(data) == N and len(set(i for i, _, _ in data)) == N, "incomplete test")
    for start in range(0, N, 4):
        offers = {a: [] for a in ARMS}
        for key, truth, scores in data[start : start + 4]:
            require(set(scores) == set(ARMS), "arms")
            for arm, item in scores.items():
                base = (
                    scores["both"] if arm in ("utility", "both") else scores["physics"]
                )
                require((item is None) == (base is None), "eligibility")
                if item:
                    p, s = item
                    require(0 < p and math.isfinite(p) and math.isfinite(s), "forecast")
                    if arm in ("utility", "selective"):
                        require(p == base[0], "changed period")
                    if arm == "refined":
                        require(
                            s == base[1] and item == scores["both"], "changed incumbent"
                        )
                    offers[arm].append((-s, key, p, truth))
        for arm, options in offers.items():
            c = counts[arm]
            if options:
                _, key, p, truth = min(options)
                kind = category(truth, p)
                good = kind < 2
                small = kind == 0
                c["correct"] += int(good)
                c["faint_correct"] += int(small)
                c["weak_correct"] += int(good and truth["weak"])
                c["false_reviews"] += int(not good)
                c["wrong_period"] += int(kind == 2)
                c["controls"] += int(kind == 3)
            else:
                c["empty"] += 1
                key, good, small = None, False, False
            outcomes[arm].append((key, good))
            faint[arm].append((key, small))
    require(
        all(
            c["correct"] + c["false_reviews"] + c["empty"] == N // 4
            for c in counts.values()
        ),
        "review count",
    )

    def compare(a):
        total = paired(outcomes["utility"], outcomes[a])
        low = paired(faint["utility"], faint[a])
        checks = dict(
            net=total["net"] >= (32 if a in ("selective", "physics") else 1),
            paired=total["one_sided"] <= 0.01,
        )
        if a == "both":
            checks["faint_gain"] = low["net"] > 0 and low["one_sided"] <= 0.01
        for h in harms:
            checks[h] = counts["utility"][h] <= counts[a][h]
        for h in protect:
            checks[h] = counts["utility"][h] >= counts[a][h]
        return dict(overall=total, faint=low, gates=checks, passed=all(checks.values()))

    comparisons = {a: compare(a) for a in ARMS[:-1]}
    return dict(
        queues=N // 4,
        synthetic=True,
        counts=counts,
        versus=comparisons,
        passed=all(c["passed"] for c in comparisons.values()),
        promoted=False,
    )


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action", choices=("train", "prepare", "predict", "score", "recount")
    )
    p.add_argument("folder", type=Path, nargs="?")
    p.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    p.add_argument(
        "--previous",
        type=Path,
        help="retired physical simulation predictions for training only",
    )
    a = p.parse_args()
    if a.action == "train":
        print(
            json.dumps(
                train(a.workers, a.previous), indent=2, sort_keys=True, allow_nan=False
            )
        )
        return
    if not a.folder and a.action != "recount":
        p.error("supply a private directory")
    raw = (HERE / "faint-model.json").read_bytes()
    if a.action == "prepare":
        a.folder.mkdir(mode=0o700, exist_ok=False)
        combine.write(a.folder / "seed", secrets.token_bytes(32), "faint-seed")
        print(prior.digest(raw), "faint-model")
        return
    locks = pop.base.distinct(
        [
            (tag, h)
            for h, tag in (
                s.split() for s in (HERE / "seals.sha256").read_text().splitlines()
            )
        ]
    )
    require(prior.digest(raw) == locks["faint-model"], "changed fit")
    model = json.loads(raw)
    require(
        tuple(model["features"]) == FEATURES
        and tuple(model["classes"]) == CLASSES
        and tuple(model["utility"]) == UTILITY
        and model["ridge"] == RIDGE,
        "different contract",
    )
    replay = a.action == "recount"
    seed = (
        bytes.fromhex((HERE / "retired-faint.hex").read_text())
        if replay
        else (a.folder / "seed").read_bytes()
    )
    require(len(seed) == 32 and prior.digest(seed) == locks["faint-seed"], "wrong seed")
    require(len(bytes.fromhex(locks["pixels-seed"])) == 32, "missing paired seed")
    for catalog in (prior.commitments(), combine.seals(), locks):
        for tag, h in catalog.items():
            if tag.endswith("-seed") and tag != "faint-seed":
                require(h != locks["faint-seed"], "reused draw")
    if a.action == "predict":
        combine.write(
            a.folder / "forecasts.json",
            predict(seed, a.workers, model),
            "faint-forecasts",
        )
        return
    for name in ("pixels-forecasts", "faint-forecasts"):
        require(len(bytes.fromhex(locks[name])) == 32, "missing commitment")
    raw = (
        predict(seed, a.workers, model)
        if replay
        else (a.folder / "forecasts.json").read_bytes()
    )
    require(prior.digest(raw) == locks["faint-forecasts"], "forecast digest")
    data = combine.records(seed, json.loads(raw, object_pairs_hook=pop.base.distinct))
    print(json.dumps(report(data), sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
