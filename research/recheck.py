"""Post-hoc test of an extra attempt after the two existing short-period passes."""

from pathlib import Path
import json
import time

import gpu
import screen
import trial


def records(path):
    return [json.loads(line) for line in Path(path).read_text().splitlines()]


def replay(mode):
    targets = json.loads(Path("targets.json").read_text())
    primary = records("station-" + mode + ".jsonl")
    filtered = records("filtered-" + mode + ".jsonl")
    assert len(targets) == len(primary) == len(filtered)
    path = Path("conditional-" + mode + ".jsonl")
    previous = records(path) if path.exists() else []
    with path.open("a") as out:
        for i, (row, base, alternative) in enumerate(zip(targets, primary, filtered)):
            if i < len(previous):
                assert previous[i]["kic"] == row["kic"]
                continue
            assert row["kic"] == base["kic"] == alternative["kic"]
            a, truth = trial.data(row, i, mode)
            assert truth == base["truth"] == alternative["truth"]
            fit = base["fit"]
            path_used = "direct"
            if not base["accepted"]:
                masked = gpu.conditioned(a, fit)
                early = masked[:, masked[4] <= 11]
                if early.shape[1] >= 800:
                    peaks, _, _ = gpu.survey(early)
                    fit = screen.evaluate(masked, peaks, polish=True)
                    path_used = "masked"
            kept = not fit["flags"]
            matched = bool(
                truth
                and kept
                and abs(fit["period"] / truth["period"] - 1) < trial.PERIOD_TOLERANCE
            )
            print(
                json.dumps(
                    dict(
                        kic=row["kic"],
                        mode=mode,
                        path=path_used,
                        fit=fit,
                        current_pass=kept,
                        current_correct=matched,
                        extra_pass=not kept and alternative["accepted"],
                        extra_correct=not kept and bool(alternative["recovered"]),
                    ),
                    allow_nan=False,
                ),
                file=out,
                flush=True,
            )
            time.sleep(0.15)


if __name__ == "__main__":
    for mode in ("injected", "inverted"):
        replay(mode)
