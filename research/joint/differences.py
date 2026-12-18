"""Post-verdict loss accounting on the retired draw. Never selects a method."""

from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import challenge
import clocks


def explain(directory):
    seed = (directory / "seed").read_bytes()
    raw = (directory / "predictions.json").read_bytes()
    verdict = json.loads((HERE / "simulation.json").read_bytes())
    assert challenge.digest(seed) == verdict["seed_sha256"]
    assert challenge.digest(raw) == verdict["predictions_sha256"]
    forecasts = json.loads(raw)
    reasons = Counter()
    for q in range(challenge.QUEUES):
        queue = [
            challenge.design(seed, q * challenge.SIZE + i)
            for i in range(challenge.SIZE)
        ]

        def pick(arm):
            eligible = [
                (-forecasts[id][arm][1], id)
                for id, *_ in queue
                if forecasts[id][arm][0] is not None
            ]
            return min(eligible)[1] if eligible else None

        first, joint = pick(0), pick(1)

        def correct(name, arm):
            if not name:
                return False
            truth = next(x[2] for x in queue if x[0] == name)
            return challenge.score(truth, forecasts[name][arm][0])

        if not correct(first, 0) or correct(joint, 1):
            continue
        reasons["losses"] += 1
        if not joint:
            reasons["unused_slot"] += 1
        if correct(first, 1):
            reasons["displaced_by_other"] += 1
            continue
        name, bank, truth, params = next(x for x in queue if x[0] == first)
        if forecasts[name][1][0] is not None:
            reasons["wrong_or_changed_period"] += 1
            continue
        reasons["joint_abstained_on_correct_host"] += 1
        i = next(
            q * challenge.SIZE + j for j, row in enumerate(queue) if row[0] == name
        )
        series = [
            challenge.instrument(challenge.rng(seed, i, s), s, truth, params)
            for s in ("K", "T")
        ]
        a, b = clocks.compare(series, bank)
        assert [clocks.prediction(a), clocks.prediction(b)] == forecasts[name]
        same = next((x for x in b if x["nominal"] == a[0]["nominal"]), None)
        if same:
            reasons.update(same["alternatives"])
    assert reasons["losses"] == verdict["paired"]["losses"]
    return reasons


if __name__ == "__main__":
    print(json.dumps(explain(Path(sys.argv[1])), sort_keys=True, indent=2))
