"""Keep held TESS epochs separate from the off-event sensitivity calculation."""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from spatial import NAMES, audit, design, read, require, seal, sha, visits


def temporal(t, dt, center, width, shifts):
    # Reuse the exact coverage cut and nine-point exposure integration.
    gains = audit.response_depth(t, None, center, width, dt, center + shifts)
    if gains is None:
        return None
    use = abs(t - center) <= 1.6 * width
    x = (t[use] - center) / width
    offsets = (t[use] - center)[:, None] + dt * np.arange(-4, 5) / 9
    signals = np.array(
        [audit.science.box(offsets - s, width).mean(axis=1) for s in shifts]
    )
    columns = np.column_stack((np.ones(len(x)), x, signals[0]))
    weights = np.linalg.pinv(columns)[2]
    response = signals @ weights
    require(np.allclose(response, gains, atol=0.000501), "local trend projection")
    return use, weights, response


def off_event(t, flux, dt, width, centers, hold, spatial, prf, loss, bounds):
    shifts = np.array(centers) - centers[0]
    depths = []
    responses = []
    disjoint = 0
    previous = -np.inf
    transfer = spatial @ prf
    # Signals are flux losses. Preserve the sign of every negative control.
    values = -flux @ spatial.T
    for trial in np.linspace(bounds[0] + 1.6 * width, bounds[1] - 1.6 * width, 300):
        left, right = trial - 1.6 * width, trial + 1.6 * width
        if np.any((left <= hold[:, 1]) & (right >= hold[:, 0])):
            continue
        fit = temporal(t, dt, trial, width, shifts)
        if fit is None:
            continue
        use, w, response = fit
        if left > previous:
            previous = right
            disjoint += 1
        depths.append(w @ values[use])
        responses.append(response)
    out = {"windows": len(depths), "disjoint": disjoint}
    if len(depths) <= 50:
        return out
    depths = np.asarray(depths)
    responses = np.asarray(responses)
    comparison = np.quantile(depths, 0.975, axis=0)
    out["level_eps"] = np.round(comparison, 5).tolist()
    out["median_eps"] = np.round(np.median(depths, axis=0), 5).tolist()
    out["above"] = (depths > comparison).sum(axis=0).tolist()
    out["trials"] = {}
    for scenario, source, change in (
        ("faint", 0, loss[0]),
        ("equal_light", 1, loss[0]),
        ("bright", 1, loss[1]),
    ):
        result = []
        for r in responses.T:
            # The linear fit commutes with injecting the entire pixel cube.
            shifted = depths + r[:, None] * change * transfer[:, source]
            hits = shifted > comparison
            result.append(
                {
                    "recovered": int(sum(hits[:, source])),
                    "other": int(sum(hits[:, 1 - source])),
                    "only": int(sum(hits[:, source] & ~hits[:, 1 - source])),
                }
            )
        out["trials"][scenario] = result
    return out


def measure(t, flux, dt, width, centers, spatial):
    out = []
    y = -flux @ spatial.T
    for center in centers:
        fit = temporal(t, dt, center, width, np.array([0.0]))
        if fit is None:
            out.append(None)
            continue
        use, w, _ = fit
        depth = w @ y[use]
        check = [audit.response_depth(t, s, center, width, dt) for s in y.T]
        require(np.allclose(depth, check, atol=1e-7), "depth disagreement")
        out.append(np.round(depth, 5).tolist())
    return out


def run(work, controls):
    spec = read(HERE / "spatial-lock.json")
    require(design(work) == spec, "spatial model commitment")
    if not controls:
        require(
            sha(HERE / "noise.json") == read(HERE / "noise-lock.json")["controls"],
            "off-event lock",
        )
    rows = {}
    for s, i, t, dt, width, centers, hold, spatial, prf, _, data, good in visits(work):
        expected = spec["visits"][s]
        require(NAMES[i] == expected["kind"], "visit kind")
        masked = np.zeros(len(t), dtype=bool)
        for left, right in hold:
            masked |= (t >= left) & (t <= right)
        # Slice rows BEFORE materializing the brightness column.
        selected = ~masked if controls else masked
        subset = data[np.flatnonzero(good)[selected]]
        cube = subset["FLUX"].astype(float).reshape((len(subset), 81))
        valid = np.isfinite(cube).all(axis=1)
        x = t[selected][valid]
        flux = cube[valid]
        if controls:
            row = off_event(
                x,
                flux,
                dt,
                width,
                centers,
                hold,
                spatial,
                prf,
                expected["loss_eps"],
                (t[0], t[-1]),
            )
        else:
            row = {"depth_eps": measure(x, flux, dt, width, centers, spatial)}
        rows[s] = {**row, "points": len(x), "missing": int(sum(~valid))}
    require(rows.keys() == spec["visits"].keys(), "lost sectors")
    return rows


def recount(noise, spec):
    require(noise.keys() == spec["visits"].keys(), "control coverage")
    result = {}
    for phase in NAMES:
        kept = [r for s, r in noise.items() if spec["visits"][s]["kind"] == phase]
        valid = [r for r in kept if "trials" in r]
        result[phase] = {
            "usable": len(valid),
            "visits": len(kept),
            "disjoint": sum(r["disjoint"] for r in kept),
            "points": sum(r["points"] for r in kept),
            "missing": sum(r["missing"] for r in kept),
        }
        if not valid:
            continue
        for name in ("faint", "equal_light", "bright"):
            rates = {}
            for j, clock in enumerate(("refit", "original")):
                levels = {}
                for key in ("recovered", "only", "other"):
                    values = [r["trials"][name][j][key] / r["windows"] for r in valid]
                    require(0 <= min(values) <= max(values) <= 1, "rate")
                    levels[key] = [round(x, 4) for x in (min(values), max(values))]
                rates[clock] = levels
            result[phase][name] = rates
    return result


if __name__ == "__main__":
    if len(sys.argv) == 1:
        noise = read(HERE / "noise.json")
        lock = read(HERE / "noise-lock.json")
        require(sha(HERE / "noise.json") == lock["controls"], "noise")
        result = recount(noise, read(HERE / "spatial-lock.json"))
    elif sys.argv[1] in ("controls", "measure"):
        result = run(Path(sys.argv[2]), sys.argv[1] == "controls")
    elif sys.argv[1] == "seal":
        result = {
            "measurements": seal([read(Path(sys.argv[2]))]),
            "controls": sha(HERE / "noise.json"),
        }
    else:
        raise ValueError("stage")
    print(json.dumps(result, allow_nan=False, sort_keys=True, indent=2))
