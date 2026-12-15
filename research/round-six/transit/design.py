"""Prospective all-subsets admission and scoring for independent conditional draws."""

from scipy.stats import binom

PER_RUN = 150
LIMIT = 175
RUNS = ("LRa03", "LRa04", "LRa05", "LRc04", "LRc05", "LRc07", "LRc08")
RATE = 0.02
ALPHA = 1 / 40


def require(ok, message):
    if not ok:
        raise ValueError(message)


def cutoff(n):
    return max(
        (i for i in range(n // 50) if binom.cdf(i, n, RATE) <= ALPHA), default=-1
    )


def power(n, gain):
    t = 0.7
    miss = 40**t * (1 + gain * (1.5 ** (-t) - 1) + 0.01 * (0.5 ** (-t) - 1)) ** n
    k = cutoff(n)
    safety = float(binom.sf(k, n, 0.002)) if k >= 0.002 * n else 1.0
    return {
        "hosts": n,
        "max_singles": k,
        "gain_miss_bound": min(1.0, miss),
        "safety_miss_bound": safety,
    }


def plan(per_run=PER_RUN, gain=0.06):
    all_runs, subset = (power(per_run * n, gain) for n in (7, 6))
    miss = sum(
        (all_runs[k] + 7 * subset[k]) for k in ("gain_miss_bound", "safety_miss_bound")
    )
    return {"full": all_runs, "omit_one": subset, "joint_floor": max(0.0, 1.0 - miss)}


def authorize(groups):
    require(
        set(groups) == set(RUNS) and all(len(v) == PER_RUN for v in groups.values()),
        "incomplete run",
    )
    ids = [i for hosts in groups.values() for i in hosts]
    require(
        len(set(ids)) == len(ids) and all(type(i) is int and i > 0 for i in ids),
        "duplicate or missing host",
    )
    require(plan()["joint_floor"] >= 0.9, "insufficient conditional power")


def check(n, gain, loss, singles):
    require(
        all(type(x) is int and x >= 0 for x in [gain, loss, singles])
        and gain + loss <= n
        and gain + singles <= n,
        "invalid paired counts",
    )
    improved = 3**gain >= 40 * 2 ** (gain + loss)
    safe = singles <= cutoff(n)
    return {
        "hosts": n,
        "gains": gain,
        "losses": loss,
        "guarded_singles": singles,
        "gain_p_upper": min(1.0, 2 ** (gain + loss) / 3**gain),
        "safety_p_upper": float(binom.cdf(singles, n, RATE))
        if singles < n // 50
        else 1.0,
        "passed": improved and safe,
    }


if __name__ == "__main__":
    import json

    print(json.dumps({"primary": plan(), "sensitivity": plan(gain=0.05)}, indent=2))
