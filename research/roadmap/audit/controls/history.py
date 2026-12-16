"""Rebuild anonymous flow counts for a single historical cutoff, all versions."""

import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[2] / "round-three/controls"))
from audit import geometry

from retain import UNTIL, VERSION


def stages(x):
    p = x["params"].get("period")
    if not x["searched"] or x["params"].get("skipped") is not None:
        if x["passed"] or x["cpu"] or x["state"]:
            raise ValueError("ineligible case advanced")
        return ("skipped",)
    if not p:
        raise ValueError("missing injected period")

    def match(t):
        return t is not None and abs(t / p - 1) < 0.0002

    branch = (
        "+".join(
            name
            for name, (t, clear) in sorted(x["paths"].items())
            if clear and match(t)
        )
        or "none"
    )
    fit = "matched" if match(x["fit"]) else "other" if x["cpu"] else "-"
    if x["cpu"] and not x["passed"]:
        raise ValueError("no screen preceding CPU")
    if x["state"] and x["cpu"] != "Needs review":
        raise ValueError("no review preceding vetting")
    if x["version"] == VERSION and (x["cpu"] == "Needs review") != bool(x["state"]):
        raise ValueError("missing vetting")
    return (
        "short" if p <= 25 else "long",
        geometry(x["params"]),
        x["passed"],
        branch,
        x["cpu"] or "-",
        fit,
        x["state"] or "-",
    )


def counts(root):
    data = json.loads((root / "ledger.json").read_bytes())
    hist = Counter()
    for x in data["rows"]:
        if x["state"] and data["manifests"][x["version"]]["vetting"] != x["source"]:
            raise ValueError("version mismatch")
        hist[(x["version"], *stages(x))] += 1
    return {"through": UNTIL, "rows": [[n, *k] for k, n in sorted(hist.items())]}


if __name__ == "__main__":
    print(json.dumps(counts(Path(sys.argv[1])), allow_nan=False, separators=(",", ":")))
