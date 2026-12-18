"""Choose between two existing proposals on retired data, before joining old outcomes."""

import io
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(HERE), str(ROOT / "station"), str(ROOT / "engine")]
import vetting

from count import chain, tally
from make import ARMS, checked, digest, read, require, write


def lock():
    chain(["design", "inputs", "choices", "seal", "join"])
    return {
        name: digest((HERE / name).read_bytes())
        for name in (
            "Intervening.md",
            "intervening.py",
            "join.json",
            "../../../station/vetting.py",
            "../../../engine/transit.py",
        )
    }


def support(samples, short):
    p, w, h = (short[key] for key in ("period", "duration", "epoch"))
    depths = [
        vetting.depths(samples, p, w, h + phase * p, True) for phase in (0, 0.25, -0.25)
    ]
    if None in depths:
        return "missing"
    main, a, b = depths
    ok = (
        main["psf_ppm"] > 0
        and main["sap_ppm"] > 0
        and main["snr"] >= 6
        and main["snr"] > max(a["snr"], b["snr"])
    )
    return "switch" if ok else "keep"


def decide(work, frozen):
    inputs = checked(work / "early.json", read(HERE / "inputs.json")["early"])
    choices = checked(work / "choose.json", read(HERE / "choices.json")["choose"])
    masks = checked(work / "masks.json", frozen["masks"])
    require(
        inputs.keys() == choices.keys()
        and set(masks) == {k for k, c in choices.items() if c and c["used"]},
        "membership",
    )
    states = {}
    for key, (short, _, _) in masks.items():
        buf = (work / "early" / (key + ".npz")).read_bytes()
        require(digest(buf) == inputs[key], "early light curve")
        with np.load(io.BytesIO(buf), allow_pickle=False) as f:
            require(np.all(f["q"] <= 11), "late data")
            zeros = np.zeros_like(f["q"])
            samples = vetting.samples(
                {
                    "TIME": f["t"],
                    "PSF_FLAT_FLUX": f["y"],
                    "SAP_FLUX": f["sap"],
                    "PSF_FLAT_FLUX_ERR": f["e"],
                    "QUARTER": f["q"],
                    "SAP_QUALITY": zeros,
                    "FLATTEN_MASK": zeros,
                }
            )
        original = choices[key]["clocks"][0]
        p, w, h = (original[k] for k in ("period", "duration", "epoch"))
        outside = abs((samples[0] - h + p / 2) % p - p / 2) > 1.25 * w
        states[key] = [support(samples, short), support(samples[:, outside], short)]
    return states


def align(work):
    seal = read(HERE / "intervening-seal.json")
    require(
        digest((HERE / "intervening-lock.json").read_bytes()) == seal["lock"], "lock"
    )
    decisions = checked(work / "switches.json", seal["switches"])
    answers = checked(work / "answers.json", read(HERE / "inputs.json")["answers"])
    out = [
        {a: decisions.pop(k, None) for a, k in zip(ARMS, keys, strict=True)}
        for keys, _ in answers
    ]
    require(not decisions, "unassigned choices")
    return out


def recount(rows, switches):
    out = {}
    for index, name in enumerate(("all_early", "between")):
        selected = []
        for row, states in zip(rows, switches, strict=True):
            require(set(states) == set(ARMS), "arm")
            chosen = {}
            for arm, item in row.items():
                flags = states[arm]
                require(
                    (flags is not None) == bool(item and item["used"]), "availability"
                )
                if flags is not None:
                    require(
                        len(flags) == 2 and set(flags) <= {"switch", "keep", "missing"},
                        "state",
                    )
                if not item or not item["decisions"]:
                    chosen[arm] = item
                    continue
                first, second = item["decisions"]
                switch = bool(flags and flags[index] == "switch")
                chosen[arm] = dict(
                    item, used=switch, decisions=[first, second if switch else first]
                )
            selected.append(chosen)
        summary = tally(selected)
        for arm, v in summary["arms"].items():
            v["switched"] = v.pop("searched_again")
            v["support_missing"] = sum(
                bool(s[arm] and s[arm][index] == "missing") for s in switches
            )
        out[name] = summary

    def shift(row, arm):
        x = row[arm]
        if x and x["decisions"]:
            a, b = [int(c["clear"] and c["match"]) for c in x["decisions"]]
            return b - a
        return None

    out["gain_both_and_loss_alone"] = sum(
        shift(r, "both") == 1 and shift(r, "long") == -1 for r in rows
    )
    return out


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "lock":
        write(
            HERE / "intervening-lock.json",
            {
                "files": lock(),
                "masks": digest((Path(sys.argv[2]) / "masks.json").read_bytes()),
            },
        )
    else:
        frozen = read(HERE / "intervening-lock.json")
        require(frozen["files"] == lock(), "source lock")
        if len(sys.argv) == 1:
            rows = checked(HERE / "votes.json", read(HERE / "join.json")["votes"])
            join = read(HERE / "intervening-join.json")
            seal = checked(HERE / "intervening-seal.json", join["seal"])
            require(
                digest((HERE / "intervening-lock.json").read_bytes()) == seal["lock"],
                "lock",
            )
            states = checked(HERE / "switches.json", join["states"])
            result = recount(rows, states)
        elif sys.argv[1] == "choose":
            result = decide(Path(sys.argv[2]), frozen)
        elif sys.argv[1] == "join":
            result = align(Path(sys.argv[2]))
        else:
            raise ValueError("stage")
        print(json.dumps(result, sort_keys=True, allow_nan=False, indent=2))
