"""Post-result control using synthetic circular velocities on the same visit dates."""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import scan
import score


def main(packet):
    seal = json.loads((HERE / "lock.json").read_bytes())
    for f, h in seal["source"].items():
        score.checked(HERE / f, h)
    data, labels = [
        json.loads(score.checked(packet / f, seal["private_inputs"][f]))
        for f in ("lines.json", "periods.json")
    ]
    tests = []
    for rows, (p, _) in zip(data["visits"], labels, strict=True):
        t = np.array([r[0] for r in rows])
        # No measured velocities. Phase zero on the first retained transit.
        v = np.cos(2 * np.pi * t / p)
        forecast = scan.single(np.column_stack([t, 100 * v, -50 * v]))
        groups = np.cumsum(np.r_[0, np.diff(t) > 0.75])
        weight = 1 / np.bincount(groups)[groups]
        # This control's squared separation uses fractions of maximum separation.
        y = v**2
        gaps = []
        for j, pair in enumerate(forecast["refits"]):
            found = pair[0] * forecast["period"]
            if score.near(found / p):
                continue
            keep = groups % 3 != j
            x, z, w = t[keep], y[keep], weight[keep]

            def residual(period, x=x, z=z, w=w):
                b = scan.fit(x, z, w, 2 / period)
                return float(w @ ((z - scan.design(x, 2 / period) @ b) ** 2))

            power = float(w @ ((z - np.average(z, weights=w)) ** 2))
            if not power > 0 or residual(p) / power > 1e-12:
                raise ValueError("noiseless reference is not exact")
            gap = (residual(found) - residual(p)) / power
            tag = "tied" if gap <= 1e-12 else "near" if gap <= 1e-3 else "larger"
            gaps.append(
                {"group_offset": j, "relative_gap": float(f"{gap:.6g}"), "class": tag}
            )
        tests.append(
            {
                "misses": gaps,
                "broad_recovered": bool(score.near(forecast["period"] / p)),
                "narrow_recovered": bool(
                    score.near(forecast["limited"] * forecast["period"] / p)
                ),
                "refits_recovered": sum(
                    bool(score.near(pair[0] * forecast["period"] / p))
                    for pair in forecast["refits"]
                ),
            }
        )
    return {"simulated": True, "windows": len(tests), "checks": tests}


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1])), sort_keys=True, indent=2))
