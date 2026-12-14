"""Export closed transfer measurements and recompute their verdicts without a GPU."""

from collections import Counter
import json
from pathlib import Path

from common import DATA, HERE, fb, sha
from transfer import GROUPS, NOISE, PULSES, REFERENCE, STORE, roster

ARMS = {"noise": NOISE, "pulses": PULSES}


def package():
    # The full roster contains both arms. Never expose it while either one is open.
    reports = {
        name: json.loads((STORE / name / "status.json").read_bytes()) for name in ARMS
    }
    if any(x["state"] != "Complete" for x in reports.values()):
        raise ValueError("Both trials must be complete")
    manifest = roster()
    source = json.loads((DATA / "blind-noise-v1/plan.json").read_bytes())
    if fb.identity(source) != REFERENCE:
        raise ValueError("Reference changed")
    studies = {}
    for name, report in reports.items():
        plan = json.loads((STORE / name / "plan.json").read_bytes())
        records = []
        for x in manifest["plan"]["rows"]:
            if x["study"] == name:
                pointer = STORE / name / (x["kic"] + ".result")
                records.append(
                    fb.read(STORE / name / (json.loads(pointer.read_bytes()) + ".json"))
                )
        if fb.identity(records) != report["results"]:
            raise ValueError("Results changed")
        studies[name] = dict(protocol=plan, records=records, report=report)
    return dict(roster=manifest, source=source, studies=studies)


def verify(bundle, expected):
    import balanced
    import pulse_trial

    manifest = bundle["roster"]
    identities = manifest["plan"]["rows"]
    if (
        manifest["seal"] != fb.identity(manifest["plan"])
        or len(identities) != len(GROUPS) * sum(ARMS.values())
        or any(
            len({x[key] for x in identities}) != len(identities)
            for key in ("kic", "gaia")
        )
        or fb.identity(bundle["source"]) != REFERENCE
        or manifest["plan"]["reference"] != REFERENCE
    ):
        raise ValueError("Invalid sampling frame or reference")
    reference = bundle["source"]["plan"]
    for name, n in ARMS.items():
        study = bundle["studies"][name]
        entries = [x for x in identities if x["study"] == name]
        report, protocol, records = study["report"], study["protocol"], study["records"]
        plan = protocol["plan"]
        seal = fb.identity(plan)
        if (
            report["state"] != "Complete"
            or report["seal"] != seal
            or protocol["seal"] != seal
            or report["results"] != expected[name]
            or fb.identity(records) != expected[name]
            or plan["study"] != name
            or plan["reference"] != REFERENCE
            or plan["roster"] != manifest["seal"]
            or report["roster"] != manifest["seal"]
            or plan["goal"] != len(records)
            or report["completed"] != len(records)
            or Counter(x["group"] for x in entries) != Counter({g: n for g in GROUPS})
        ):
            raise ValueError("Study identity or balance failed")
        files = ["transfer.py", "balanced.py", "blind_noise.py"]
        if name == "pulses":
            files += ["pulse_trial.py", "pulse_bank.py", "brighten.py"]
        if (
            plan["files"] != {f: sha(HERE / f) for f in files}
            or manifest["plan"]["selector"] != plan["files"]["transfer.py"]
        ):
            raise ValueError("Use the source revision matching the study")
        for entry, record in zip(entries, records, strict=True):
            if (record["kic"], record["group"], record["seal"]) != (
                entry["kic"],
                entry["group"],
                seal,
            ):
                raise ValueError("Host or protocol mismatch")
        compute = balanced.quantify if name == "noise" else pulse_trial.summarize
        decision = compute(records, reference)
        if fb.identity(decision) != fb.identity({k: report[k] for k in decision}):
            raise ValueError("Statistical replay mismatch")
        print(
            name,
            "passed" if decision["passed"] else "held",
            decision["usable"],
            "usable",
            report["results"],
        )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    for arm in ARMS:
        parser.add_argument("--" + arm, required=True, help="Published result hash")
    args = parser.parse_args()
    verify(json.loads(args.file.read_bytes()), vars(args))
