"""Reproduce the round-four checks, optionally refitting raw, already cached images."""

import argparse
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from capacity import admission
from power import require


def run(name, *args, compare=None):
    script = ROOT / name
    cmd = [sys.executable, "-BI", str(script), *args]
    if compare is None:
        subprocess.run(cmd, check=True)
    else:
        actual = subprocess.check_output(cmd)
        require(
            json.loads(actual) == json.loads((script.parent / compare).read_bytes()),
            f"changed result for {name}",
        )
        print(name, "matched", flush=True)


def verify(refit):
    current = admission()
    stored = json.loads((ROOT / "admission.json").read_bytes())
    require(current == stored, "admission mismatch")
    for name in ("motion", "physical"):
        require(not current[name]["ready"], "unexpected allocation")
    require(
        not any(a["feasible"] for a in current["spent_stress_replay"].values()),
        "old unsupported trial incorrectly admitted",
    )
    run("physical/context.py", compare="coverage.json")
    run("physical/experiment.py", compare="simulation.json")
    run("motion/check.py")
    if refit:
        run("motion/motion.py", compare="ledger.json")
        run("adaptive/replay.py", "--check")
    if current["blind"]["ready"]:
        run("blind/trial.py", "replay" if refit else "verify")
    else:
        require(not (ROOT / "blind/result").exists(), "outcomes for blocked trial")
        if refit:
            run("blind/enroll.py")
        print("LRc03 held before generation")
    print("Verified research records. No production authorization.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--refit", action="store_true")
    verify(parser.parse_args().refit)
