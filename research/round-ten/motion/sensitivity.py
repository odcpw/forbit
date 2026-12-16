"""Post-result numerical sensitivity and new simulated trajectories on the same pixels."""

import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from study import DRAWS, GROUPS, SEED, SITES, prepare, run, sha, visit

BATCHES = 16


def sensitivity(root):
    fields, records, plan = prepare(root, False)
    original = json.loads((Path(__file__).parent / "summary.json").read_bytes())
    repeat = []
    difference = Counter()
    means = []
    # Repeating the identical blank would inflate the control count.
    stress = {g: Counter() for g in GROUPS if g != "blank"}
    for i, (field, recs, assignment) in enumerate(
        zip(fields, records, plan["assignments"], strict=True)
    ):
        if assignment is None:
            continue
        obs = [visit(field, j, root, recs, Counter()) for j in range(3)]
        loc = SITES[assignment["cells"][2]]
        base, record = run(field, obs, loc, SEED + i, Counter())
        repeat.append([i, record])
        refined, high = run(field, obs, loc, SEED + i, Counter(), order=9, power=8)
        for (g, j, k, a), (h, l, m, b) in zip(record, high, strict=True):
            if (g, j, k) != (h, l, m):
                raise ValueError("training drift")
            for method, x, y in zip(("grid", "mean", "marginal"), a, b, strict=True):
                difference[method] += int(x != y)
        means.append(
            [
                [scores[g]["marginal_recovered"] for g in ("bright", "faint")]
                for scores in (base, refined)
            ]
        )
        for block in range(BATCHES):
            stats, _ = run(field, obs, loc, 731000 + 100 * i + block, Counter())
            for key, result in stress.items():
                result.update(stats[key])
        print("Sensitivity field", len(repeat), file=sys.stderr, flush=True)
    if sha(json.dumps(repeat).encode()) != original["votes"]:
        raise ValueError("different original decisions")
    return {
        "schedules": len(repeat),
        "higher_order_changes": difference,
        "bright_faint_pairs_low_high": means,
        "additional_draws_per_schedule": DRAWS * BATCHES,
        "development_only": True,
        "stress": stress,
    }


if __name__ == "__main__":
    print(
        json.dumps(sensitivity(Path(sys.argv[1]).resolve()), indent=2, sort_keys=True)
    )
