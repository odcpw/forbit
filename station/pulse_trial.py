"""Fixed paired replay on a disjoint set of real hosts. No discovery or contact writes."""

import numpy as np
from scipy.stats import binomtest

import balanced
from common import fb
import pulse_bank as bank
from transfer import GROUPS, NOISE, PULSES

CONTROLS = ("unchanged", "sinusoid", "flare")
METHODS = ("baseline", "candidate")


def challenge(row, noise):
    """Balance period range and shape within each stratum. Never condition phase on gaps."""
    i = row["index"] - NOISE
    seed = int(fb.identity(["pulse-transfer-v1", row["kic"]])[:16], 16)
    rng = np.random.default_rng(seed)

    def loguniform(a, b):
        return float(np.exp(rng.uniform(np.log(a), np.log(b))))

    p = loguniform(*bank.BANDS[i % 2])
    width = float(min(0.07 * p, 0.6, loguniform(0.055, 0.15) * p**0.30))
    return dict(
        seed=seed,
        period=p,
        epoch=float(rng.uniform(0, p)),
        width=width,
        amplitude=float(np.clip(noise * loguniform(0.5, 10), 0.00008, 0.03)),
        shape="rounded" if i % 4 < 2 else "gaussian",
        sinusoid=loguniform(0.3, 35),
        phase=float(rng.uniform(0, 2 * np.pi)),
        flare=float(rng.uniform(0.1, 0.9)),
    )


def inject(table, kind, truth):
    if kind == "unchanged":
        return
    ok = np.isfinite(table["TIME"])
    t = table["TIME"][ok].astype(float)
    if kind == "sinusoid":
        x = 2 * np.pi * t / truth["sinusoid"] + truth["phase"]
        y = np.sin(x) + 0.25 * np.cos(2 * x)
    elif kind == "flare":
        dt = t - (t.min() + truth["flare"] * np.ptp(t))
        y = 4 * np.exp(np.minimum(dt / 0.02, -dt / 0.18))
    elif kind == "signal":
        p = truth["period"]
        # Integrate over long cadences. Shapes and phases are independent of the search grid.
        y = np.zeros_like(t)
        for shift in np.arange(-3, 4) * (0.0204336 / 7):
            u = ((t + shift - truth["epoch"] + p / 2) % p - p / 2) / truth["width"]
            y += (
                np.exp(
                    -np.log(2) * (2 * u) ** (6 if truth["shape"] == "rounded" else 2)
                )
                / 7
            )
    else:
        raise ValueError(kind)
    for column, scale in (("PSF_FLAT_FLUX", 1), ("SAP_FLUX", 0.75)):
        table[column][ok] *= 1 + scale * truth["amplitude"] * y


def coverage(a):
    early = a[4] <= bank.SPLIT
    return bool(
        min(early.sum(), (~early).sum()) >= 800
        and np.ptp(a[0, early]) >= 180
        and np.ptp(a[0, ~early]) >= 60
    )


def recovered(p, truth, edges):
    # A half/double period cannot score. Require phase agreement across the whole baseline.
    if abs(p["period"] / truth["period"] - 1) > 0.0002:
        return False
    period = truth["period"]
    delta = (p["epoch"] - truth["epoch"] + period / 2) % period - period / 2
    cycles = np.rint((np.asarray(edges) - p["epoch"]) / period)
    return bool(
        np.max(abs(delta + cycles * (p["period"] - period))) <= truth["width"] / 2
    )


def replay(row, raw):
    import brighten
    import screen
    import nullgrid

    k = row["kic"]
    base = screen.unpack(k, raw)[0]
    if not coverage(base):
        raise nullgrid.InsufficientCoverage("Original observation coverage")
    early = base[4] <= bank.SPLIT
    truth = challenge(row, float(np.median(base[2, early])))
    edges = base[0, [0, -1]].tolist()

    def compare(kind):
        candidate = []

        def prepare(_, table):
            inject(table, kind, truth)
            candidate.append(bank.series(table))

        a = screen.unpack(k, raw, prepare)[0]
        before = []
        if coverage(a):
            a[1] = 2 - a[1]
            for band in bank.BANDS:
                b = brighten.pulse(a, *band)
                if not b["flags"]:
                    before.append(b)
        after = (
            bank.search(candidate[0])
            if coverage(candidate[0])
            else dict(proposals=[], modes=[])
        )
        accepted = [p for p in after["proposals"] if p and p["passed"]]
        return dict(baseline=before, candidate=accepted, diagnostic=after)

    cases = {kind: compare(kind) for kind in (*CONTROLS, "signal")}
    return dict(truth=truth, edges=edges, cases=cases)


def summarize(results, _reference):
    # Pair the methods within host. No treating three correlated negative runs as three stars.
    rows = [x for x in results if "cases" in x]
    paired = []
    controls = {kind: {m: 0 for m in METHODS} for kind in (*CONTROLS, "any")}
    extra_hosts = 0
    for r in rows:
        cases = r["cases"]
        recovered_by = [
            any(recovered(p, r["truth"], r["edges"]) for p in cases["signal"][m])
            for m in METHODS
        ]
        paired.append((r["group"], *recovered_by))
        for m in METHODS:
            for kind in CONTROLS:
                controls[kind][m] += int(bool(cases[kind][m]))
            controls["any"][m] += int(any(cases[kind][m] for kind in CONTROLS))
        extra_hosts += int(
            any(cases[k]["candidate"] and not cases[k]["baseline"] for k in CONTROLS)
        )
    strata = []
    for group in GROUPS:
        pairs = [(a, b) for g, a, b in paired if g == group]
        strata.append(
            dict(
                group=group,
                n=len(pairs),
                baseline=sum(a for a, b in pairs),
                candidate=sum(b for a, b in pairs),
            )
        )
    wins = sum(b and not a for _, a, b in paired)
    losses = sum(a and not b for _, a, b in paired)
    p = (
        float(binomtest(wins, wins + losses, 0.5, alternative="greater").pvalue)
        if wins + losses
        else 1.0
    )
    passed = (
        all(x["n"] == PULSES and x["candidate"] >= x["baseline"] for x in strata)
        and extra_hosts == 0
        and p < 0.025
    )
    return dict(
        usable=len(rows),
        skipped=len(results) - len(rows),
        strata=strata,
        controls=controls,
        baseline=sum(a for _, a, b in paired),
        candidate=sum(b for _, a, b in paired),
        wins=wins,
        losses=losses,
        extra_hosts=extra_hosts,
        paired_p=p,
        passed=passed,
        scope="Recovery of synthetic pulses in archived light curves. Control flags measure workload, not astrophysical false alarms.",
    )


if __name__ == "__main__":
    balanced.run(
        "pulses",
        dict(
            endpoint="Paired exact-period and phase recovery per host",
            gate="All hosts usable, one-sided paired exact p < 0.025, no cohort regression, no extra control-trigger hosts",
            controls=CONTROLS,
        ),
        ["brighten.py", "pulse_bank.py", "pulse_trial.py"],
        replay,
        summarize,
    )
