"""Post-failure check of the probability of sampling no residual clear cells."""

import json
from fractions import Fraction
from math import comb, prod
from pathlib import Path


def miss(region):
    base, remainder, factors = 0, 0, []
    for stratum in region:
        cells = stratum["cells"]
        size = len(cells)
        take = size if stratum["census"] else min(size, max(2, (size + 9) // 10))
        clears = sum(row[-1] for row in cells)
        if size == take:
            base += clears
        elif clears:
            hits = sum(1 for row in cells if row[-1])
            remainder += clears
            factors.append(Fraction(comb(size - hits, take), comb(size, take)))
    if not remainder:
        return base, 0, 0.0
    return base, remainder, float(prod(factors))


if __name__ == "__main__":
    strata = json.loads(Path(__file__).with_name("cells.json").read_bytes())["strata"]
    for area in sorted({s["region"] for s in strata}):
        print(area, *miss(s for s in strata if s["region"] == area))
