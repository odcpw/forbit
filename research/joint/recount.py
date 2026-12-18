"""Offline replay of the retired synthetic trial and checks on public aggregate counts."""

import hashlib
import json
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import challenge
import differences
import forecast


def load(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def require(condition, name):
    if not condition:
        raise ValueError(name)


def audit():
    seals = {
        label: hexsum
        for hexsum, label in (
            line.split() for line in (HERE / "seals.sha256").read_text().splitlines()
        )
    }
    trial = load("simulation")
    require(not trial["promoted"] and not trial["simulation_pass"], "verdict")
    require(trial["seed_sha256"] == seals["synthetic-seed"], "seed")
    require(
        trial["predictions_sha256"] == seals["synthetic-predictions"], "predictions"
    )
    overlap, inventory = load("overlap"), load("inventory")
    pilot, readback, paired = load("development"), load("retrieval"), load("paired")
    require(
        pilot["plan_sha256"]
        == readback["plan_sha256"]
        == seals["historical-visit-plan"],
        "visit plan",
    )
    require(
        sum(overlap["tess"]["disjoint"].values()) == overlap["searched"], "coverage"
    )
    require(
        inventory["paired"]["checked"]["objects"]
        == overlap["tess"]["unflagged_target"]
        == pilot["development"]["objects"],
        "enrollment",
    )
    ground = inventory["fading"]
    require(
        ground["no_clean_pair"]
        + ground["no_pair"]
        + ground["undeclared_or_incompatible_clock"]
        + ground["checked"]["objects"]
        == overlap["lab"]["Fading_reports"],
        "paired clocks",
    )
    checks = pilot["retrieval"]
    selected = readback["selected"]
    require(
        checks["selected"]["bytes"]
        == selected["original_bytes"]
        <= checks["first"]["bytes"],
        "byte cost",
    )
    require(
        selected["verified_visits"] == pilot["development"]["planned"], "replay size"
    )
    for metric, counts in paired.items():
        require(
            sum(counts.values()) == selected["verified_visits"], "paired denominator"
        )
        for arm, transition in [("first", "loss"), ("selected", "gain")]:
            require(counts["both"] + counts[transition] == checks[arm][metric], metric)
    print("Aggregate identities balance. Private measurements are not checked here.")


def simulate():
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)
        seed = bytes.fromhex((HERE / "retired-seed.hex").read_text())
        (path / "seed").write_bytes(seed)
        forecast.main(path)
        raw = (path / "predictions.json").read_bytes()
        trial = load("simulation")
        require(
            hashlib.sha256(raw).hexdigest() == trial["predictions_sha256"],
            "prediction digest",
        )
        measured = challenge.evaluate(seed, json.loads(raw))
        for key, value in measured.items():
            require(trial[key] == value, key)
        require(differences.explain(path) == load("losses"), "loss accounting")
    print(
        "Retired simulation reproduced, including all forecasts and the failed decision."
    )


if __name__ == "__main__":
    audit()
    if sys.argv[1:] == ["--simulate"]:
        simulate()
    elif sys.argv[1:]:
        raise SystemExit("recount.py [--simulate]")
