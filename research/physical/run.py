"""Stream forecasts without station writes. Join truth only after the commitments."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import population as pop
import detect
import calibration

require = pop.require


def encode(value):
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()


def digest(data):
    return sha256(data).hexdigest()


def commitments():
    pairs = [line.split() for line in (HERE / "seals.sha256").read_text().splitlines()]
    return pop.base.distinct([(tag, h) for h, tag in pairs])


def backgrounds(group, root):
    if group == "archive":
        require(root is not None, "missing station root")
        yield from pop.archived(root, commitments()["backgrounds"])
    else:
        yield from (None for _ in range(pop.HOSTS[group]))


def predict_one(task):
    seed, i, bg, training = task
    name, bank, (first, later) = pop.observation(seed, i, bg)
    return name, detect.forecast(first, later, bank, training)


def predict(seed, group, root, workers):
    inputs = (
        (seed, i, bg, group == "training")
        for i, bg in enumerate(backgrounds(group, root))
    )
    out = []
    with ProcessPoolExecutor(workers) as pool:
        while batch := list(islice(inputs, workers * 4)):
            out.extend(pool.map(predict_one, batch, chunksize=2))
    require(len(pop.base.distinct(out)) == pop.HOSTS[group], "changed batch size")
    return out


def answers(seed, group, root, rows):
    require(len(pop.base.distinct(rows)) == pop.HOSTS[group], "incomplete draw")
    for i, bg in enumerate(backgrounds(group, root)):
        name, truth = pop.answer(seed, i, bg)
        require(name == rows[i][0], "changed draw order")
        yield name, truth, rows[i][1]


def fit_model(seed, rows):
    data = list(answers(seed, "training", None, rows))
    x, y = [], []
    for i in range(0, len(rows), 4):
        offered = [
            (-row[1], name, pop.base.score(truth, row[0]))
            for name, truth, row in data[i : i + 4]
            if row
        ]
        if offered:
            rank, _, ok = min(offered)
            x.append(-rank)
            y.append(int(ok))
    return calibration.fit(x, y)


def calibrated():
    data = (HERE / "model.json").read_bytes()
    require(digest(data) == commitments()["model"], "changed calibrator")
    return json.loads(data)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["forecast", "score", "recount"])
    p.add_argument("group", choices=list(pop.HOSTS))
    p.add_argument("--root", type=Path)
    p.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = p.parse_args()
    name = args.group
    seals = commitments()
    if args.action == "recount":
        seed = bytes.fromhex(json.loads((HERE / "retired.json").read_bytes())[name])
    else:
        seed = sys.stdin.buffer.read(32)
    require(len(seed) == 32 and digest(seed) == seals[name + "-seed"], "wrong seed")
    if name != "training":
        calibrated()
    if args.action == "forecast":
        sys.stdout.buffer.write(encode(predict(seed, name, args.root, args.workers)))
        return
    if name != "training":
        require(
            all(g + "-forecasts" in seals for g in ("simulation", "archive")),
            "incomplete commitments",
        )
    if args.action == "recount":
        raw = encode(predict(seed, name, args.root, args.workers))
    else:
        raw = sys.stdin.buffer.read()
    require(digest(raw) == seals[name + "-forecasts"], "changed predictions")
    rows = json.loads(raw, object_pairs_hook=pop.base.distinct)
    if name == "training":
        result = fit_model(seed, rows)
    else:
        import evaluate

        result = evaluate.report(
            list(answers(seed, name, args.root, rows)), calibrated(), name
        )
    print(json.dumps(result, sort_keys=True, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
