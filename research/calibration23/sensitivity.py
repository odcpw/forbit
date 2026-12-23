"""Exact worked examples under independent and shared phase errors."""

import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ranks import plan, tail

# Size frozen for an illustrative budget, not a scientific enrollment.
N = 163787
budget = 0.05 / (N * math.fsum(1 / i for i in range(1, N + 1)))


def examples():
    data = []
    for k in range(2, 9):
        n = plan.minimum_blocks(k, budget)
        a, b = tail([1] * (n - 1), k)
        c, d = tail([1] * (n - 2) + [2], k)
        assert a / b <= budget and (n == 10 or k * a / b > budget)
        # The top-rank event has probability 1/K if every block repeats
        # one latent rank. No timing study can turn it into K**(-n).
        data.append(
            dict(
                slots=k,
                minimum_visits=n,
                perfect_drop_best=a / b,
                one_second_drop_best=c / d,
                perfect_independent=k ** (-n),
                perfect_shared=1 / k,
            )
        )
    return dict(stars=N, field_budget=budget, examples=data, promoted=False)


if __name__ == "__main__":
    print(json.dumps(examples(), indent=2))
