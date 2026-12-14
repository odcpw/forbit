"""Run the full colour analysis on a deterministic artificial sky, with no archive access."""

import json
import time

import numpy as np

import colour_model as model


def fields():
    rng = np.random.default_rng(5784531)
    index = 0
    for role in ("fit", "calibration", "test"):
        for j in range(model.PLAN[role]):
            program = ("bright", "dark")[j % 2]
            centre = [10 * (index % 36), -35 + 10 * (index // 36)]
            meta = dict(id=index, role=role, tag=f"{program}/{index}", center=centre)
            rows = []
            for i in range(model.PLAN["per_field"] if role == "test" else 256):
                kind = rng.choice(model.CLASSES)
                z = 0 if kind == "STAR" else float(rng.uniform(0.03, 0.6))
                tilt = rng.normal(0.5, 0.24)
                flux = 10 ** rng.uniform(0, 2) * model.WAVE**tilt
                flux *= np.exp(rng.normal(0, 0.045, 5))
                error = flux * rng.uniform(0.02, 0.12, 5)
                rows.append(
                    dict(
                        id=f"sim-{index}-{i}",
                        kind=str(kind),
                        sub="G" if kind == "STAR" else "",
                        ra=centre[0],
                        dec=centre[1],
                        z=z,
                        shape="PSF",
                        system="S",
                        ebv=0.02,
                        flux=flux.tolist(),
                        ivar=(1 / error**2).tolist(),
                    )
                )
            index += 1
            yield meta, rows


if __name__ == "__main__":
    t = time.perf_counter()
    result = model.evaluate(list(fields()))
    print(
        json.dumps(
            dict(
                simulated=True,
                eligible_for_review=False,
                result_hash=model.digest(result),
                seconds=round(time.perf_counter() - t, 2),
                measurements=result["n"],
                recovery=result["recovery"],
                background=result["background"],
            ),
            indent=2,
        )
    )
