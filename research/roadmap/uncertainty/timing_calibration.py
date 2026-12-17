"""Endpoint truth is added only by the operator after forecast commitment."""

from functools import cache

import numpy as np
from study import bind, settings


def annotator(work, annotate):
    """Add signed errors in units of submitted duration, never the true times."""
    import model
    from bind import inject
    from evaluate import correct

    @cache
    def draws():
        # Replay the locked generator and observe its first render (short train).
        # Do not reproduce the RNG draw order in a second implementation.
        seed = (work / "seed").read_bytes()
        timing = {}
        render = inject.render

        def observe(t, period, epoch, width, shape, shifts):
            parameters.append(shifts)
            return render(t, period, epoch, width, shape, shifts)

        with settings(inject, render=observe):
            for i, k in enumerate(bind.read(work / "selection.json")):
                parameters = []
                rng = np.random.default_rng(
                    int(bind.enroll.key(seed, "scene/" + k), 16)
                )
                _, a = inject.draw(np.empty(0), i, rng)
                key = bind.enroll.key(seed, "token/untouched/" + k)
                timing[key] = (a, parameters[0])
        return timing, bind.read(work / "packet/tasks.json")

    def joined(prediction, tie, present, a, arm):
        t = annotate(prediction, tie, present, a, arm)
        if arm not in ("faint", "strong") or not correct(
            {"n": a["n"], "arms": {arm: t}}, arm, 1
        ):
            return t
        if not t["rivals"]["ephemeris"]["covered"]:
            return t
        timing, tasks = draws()
        original, (amplitude, cycle, phase) = timing[a["tokens"]["untouched"]]
        if any(a[k] != v for k, v in original.items()):
            raise ValueError("inconsistent scene parameters")
        token = a["tokens"][arm]
        path = work / "packet" / (token + ".npz")
        if bind.sha(path) != tasks[token]:
            raise ValueError("changed endpoint input")
        with np.load(path, allow_pickle=False) as obs:
            day, y, q = obs["t"], obs["y"], obs["q"]
        use = (q > 11) & np.isfinite(day + y) & (y > 0)
        trial = prediction["refits"][t["pick"][1]]
        width = trial["duration"] * 24 / 24
        scene = model.Events(
            day[use], y[use], q[use], trial["period"], trial["epoch"], width, a["n"]
        )
        endpoint = trial["epoch"] + scene.day[-1]
        step = a["p"] / a["n"]
        nominal = a["h"] + step * round((endpoint - a["h"]) / step)
        shift = amplitude * np.sin(2 * np.pi * nominal / cycle + phase)
        t["match"] = {
            "nominal": float((endpoint - nominal) / width),
            "realized": float((endpoint - nominal - shift) / width),
        }
        return t

    return joined


def summarize(rows):
    """Descriptive paired errors. Keep the timing regimes and host counts separate."""
    from evaluate import correct

    out = {}
    for regime in (0, 1):
        cases = []
        eligible = 0
        for i, r in enumerate(rows):
            if r["timing"] != regime:
                continue
            for arm in ("faint", "strong"):
                t = r["arms"][arm]
                if not correct(r, arm, 1):
                    continue
                eligible += 1
                e = t["rivals"]["ephemeris"]
                if not e["covered"]:
                    continue
                if (
                    not e["error"] > 0
                    or not regime
                    and t["match"]["nominal"] != t["match"]["realized"]
                ):
                    raise ValueError("invalid endpoint measurement")
                cases.append((i, t["match"], e))
        group = {
            "eligible": eligible,
            "measured": len(cases),
            "hosts": len({i for i, _, _ in cases}),
        }
        if cases:
            for name in ("nominal", "realized"):
                prior, updated, sigma = np.array(
                    [(m[name], m[name] + e["delay"], e["error"]) for _, m, e in cases]
                ).T
                before, after = np.abs(prior), np.abs(updated)
                group[name] = {
                    "median": [float(np.median(v)) for v in (before, after)],
                    "p90": [float(np.quantile(v, 0.9)) for v in (before, after)],
                    "improved": int(sum(after < before)),
                    "within_sigma": [int(sum(after <= k * sigma)) for k in (1, 2, 3)],
                }
        out[str(regime)] = group
    return out
