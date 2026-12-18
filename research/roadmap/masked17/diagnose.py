"""Post-study attribution on retired data. Never returns a policy or a new decision."""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import search_again as trial
from make import ARMS, checked, digest, read, require, write


def rerun(folder, station):
    trial.vet.check(station)
    sys.path.insert(0, str(station / "station"))
    import gpu

    inputs = checked(folder / "early.json", read(HERE / "inputs.json")["early"])
    choices = checked(folder / "choose.json", read(HERE / "choices.json")["choose"])
    diagnostics = {}
    for k, choice in choices.items():
        if not choice or not choice["used"]:
            continue
        train, *_ = trial.packet(folder, k, "early", inputs[k])
        short = trial.refine(train, gpu.survey(train)[0], False)["best"]
        alt = gpu.conditioned(train, dict(short, hours=24 * short["duration"]))
        require(
            short["snr"] >= 12 and alt.shape[1] >= 800 and np.ptp(alt[0]) >= 180,
            "policy",
        )
        for q in np.unique(alt[4]):
            use = alt[4] == q
            alt[1, use] = trial.background(alt[0, use], alt[1, use])
        masked = trial.expanded(
            alt, alt[0], (1 - alt[1]) * 1e6, alt[4], gpu.survey(alt, 60, 300)[0]
        )
        require(masked == choice["clocks"][1], "different decision")
        diagnostics[k] = [
            short,
            digest(train[0].astype("<f8").tobytes()),
            digest(alt[0].astype("<f8").tobytes()),
        ]
        if len(diagnostics) % 50 == 0:
            print("Reproduced", len(diagnostics), flush=True)
    write(folder / "masks.json", diagnostics)
    print(digest((folder / "masks.json").read_bytes()), flush=True)


def explain(folder):

    sys.path.insert(0, str(HERE.parents[2] / "engine"))
    import transit

    answers = checked(folder / "answers.json", read(HERE / "inputs.json")["answers"])
    votes = checked(HERE / "votes.json", read(HERE / "join.json")["votes"])
    records = read(folder / "masks.json")
    hashes = checked(folder / "early.json", read(HERE / "inputs.json")["early"])
    results = {k: Counter() for k in ("long", "both", "lost_long", "gained_both")}
    for (tags, target), row in zip(answers, votes, strict=True):
        for arm, tag in zip(ARMS, tags, strict=True):
            require(
                (tag in records) == bool(row[arm] and row[arm]["used"]), "mask missing"
            )
            if tag not in records or arm not in ("long", "both"):
                continue
            short, before, after = records[tag]
            path = folder / "early" / (tag + ".npz")
            require(digest(path.read_bytes()) == hashes[tag], "early data")
            with np.load(path, allow_pickle=False) as f:
                zeros = np.zeros_like(f["t"])
                data = {
                    "QUARTER": f["q"],
                    "SAP_QUALITY": zeros,
                    "FLATTEN_MASK": zeros,
                    "TIME": f["t"],
                    "PSF_FLAT_FLUX": f["y"],
                    "PSF_FLAT_FLUX_ERR": f["e"],
                    "SAP_FLUX": f["sap"],
                }
                table = np.rec.fromarrays(list(data.values()), names=list(data))
                t = transit.series(table, "observed")[0]
            require(digest(t.astype("<f8").tobytes()) == before, "time samples")
            p, h, d = target
            period = short["period"]
            mask = abs((t - short["epoch"] + period / 2) % period - period / 2) <= min(
                0.68 * short["duration"], 0.12 * period
            )
            require(digest(t[~mask].astype("<f8").tobytes()) == after, "station mask")
            inside = abs((t - h + p / 2) % p - p / 2) < d / 2
            old, new = [c["match"] and c["clear"] for c in row[arm]["decisions"]]
            groups = [arm]
            if arm == "long" and old and not new:
                groups.append("lost_long")
            if arm == "both" and new and not old:
                groups.append("gained_both")
            n = round(p / period)
            for group in groups:
                results[group].update(
                    alias_and_majority=int(
                        n >= 2
                        and abs(p / (n * period) - 1) <= 0.0002
                        and np.count_nonzero(inside & mask) > inside.sum() / 2
                    ),
                    searched=1,
                    full=int(inside.any() and mask[inside].all()),
                    majority=int(np.count_nonzero(inside & mask) > inside.sum() / 2),
                    alias=int(n >= 2 and abs(p / (n * period) - 1) <= 0.0002),
                    removed=int((inside & mask).sum()),
                    available=int(inside.sum()),
                )
    return results


if __name__ == "__main__":
    if len(sys.argv) == 3:
        rerun(Path(sys.argv[1]), Path(sys.argv[2]))
    else:
        print(json.dumps(explain(Path(sys.argv[1])), sort_keys=True, indent=2))
