"""Descriptive accounting after both seals are public. No changes to any decision."""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "rotation"), str(HERE.parent / "forecast")]
import activity
import predict
from common9 import load, require, seal, sha, validate_inputs
from results import evaluate, hit


def visibility(t, clock, other):
    """Count every bracketed opportunity, including those with quiet central flux."""
    p, h, w = clock
    x = t - h
    centers = np.abs(x - p * np.rint(x / p)) < 0.8 * (w / 2)
    # Use the same window rule, with a dip in every possible central sample.
    return predict._events(t, -centers.astype(float), clock, other)


def reasons(t, y, u, v, pair, gp, future):
    """Return the first unmet requirement in a fixed reporting order for each test."""
    pair = np.array(pair)
    scores, depths = activity.scores(t, y, pair)
    require(np.isfinite(scores).all(), "nonfinite activity result")
    a = "kept"
    if min(depths) <= 0:
        a = "depth"
    elif scores[-1] - max(scores[:-1]) < activity.LIMIT:
        a = "background" if scores[0] == max(scores[:-1]) else "one_clock"
    require((a == "kept") == gp, "different activity decision")

    score, mode, positive = predict.scores(t, y, u, v, pair)
    require(np.isfinite(list(score.values())).all(), "nonfinite forecast")
    rival = max((k for k in score if k != "pair"), key=score.get)
    gap = score["pair"] - score[rival]
    f = "kept"
    if not positive:
        f = "depth"
    elif min(visibility(u, mode[i], mode[1 - i]) for i in (0, 1)) < 2:
        f = "coverage"
    elif min(predict._events(u, v, mode[i], mode[1 - i]) for i in (0, 1)) < 2:
        f = "event_count"
    elif gap < predict.LIMIT:
        f = "margin_" + rival.split("_")[0]
    require((f == "kept") == future, "different forecast decision")
    return a, f


def report(folder):
    require(evaluate(HERE) == load(HERE / "result.json"), "check public record")
    lock, cases = validate_inputs(folder)
    pred = load(folder / "predictions.json")
    require(
        seal(lock, pred) == load(HERE / "sealed.json"), "different early predictions"
    )
    counts = defaultdict(Counter)

    def read(token, index):
        path = folder / ("early", "future")[index] / (token + ".npz")
        require(sha(path.read_bytes()) == cases[token][index], "different inputs")
        with np.load(path, allow_pickle=False) as doc:
            return doc["t"], doc["y"]

    for line in (HERE / "pairs.jsonl").read_text().splitlines():
        (_, _, truth, tokens), packet = json.loads(line)
        for i, token in enumerate(tokens):
            pair = pred[token][1]
            if not pair:
                continue
            group = ("pair", "single", "untouched", "binary")[i]
            if i == 0:
                group = "correct" if hit(pair, truth) else "wrong"
            a, f = reasons(*read(token, 0), *read(token, 1), pair, *packet[i][2:])
            row = counts[group]
            row["joint"] += 1
            row["activity_" + a] += 1
            row["forecast_" + f] += 1
            row["both_kept"] += int(a == f == "kept")
    return counts


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=2, sort_keys=True))
