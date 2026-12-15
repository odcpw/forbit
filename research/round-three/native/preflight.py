"""Timing and detectability check on already-opened CoRoT observations."""

import sys, json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "blind"))
from acquire import CACHE, sha
from estimator import measure
from population import scenes, fits, np


def native(p):
    data = fits.getdata(p)
    t = data["DATEJD"].astype(float)
    y = data["WHITEFLUX"].astype(float)
    ok = np.isfinite(t + y) & (y > 0) & (data["STATUS"] == 0)
    return 3 * (t[ok] - t[0]), y[ok] / np.median(y[ok]) - 1


def worker(z):
    i, row = z
    path = CACHE / row["file"]
    if sha(path.read_bytes()) != row["sha256"]:
        raise ValueError("source mismatch")
    t, y = native(path)
    return [
        measure(**d) for kind, d in scenes(333145 + i, t, y) if kind.startswith("gap")
    ]


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    rows = json.loads(
        (Path(__file__).resolve().parents[1] / "blind/sources.json").read_bytes()
    )
    with ProcessPoolExecutor(4) as pool:
        result = list(pool.map(worker, enumerate(rows)))
    arms = ["baseline", "nominal", "guarded"]

    def passed(d, a):
        return d[a] if a == "baseline" else d[a]["passed"]

    output = dict(
        sources=len(result),
        status="development after reveal",
        median_separated_events=float(
            np.median([c[0]["separated_events"] for c in result])
        ),
    )
    for arm in arms:
        output[arm] = dict(
            single=sum(passed(c[0], arm) for c in result),
            pair=sum(passed(c[1], arm) for c in result),
            retained=sum(passed(c[1], arm) and c[1]["baseline"] for c in result),
        )
    print(json.dumps(output, indent=2))
