"""Check the round-three public records offline. Use --refit for full CoRoT replay."""

import argparse
from collections import Counter
from datetime import datetime
from hashlib import sha256
import json
from math import comb, isclose
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
B = ROOT / "blind"
R = B / "result"


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_bytes())


def require(ok, description):
    if not ok:
        raise ValueError(description)


def validate():
    previous = utc = None
    for i, expected in enumerate(
        [["spec"], ["manifest"], ["decisions"], ["summary", "reveal"]]
    ):
        f = R / f"seal-{i}.json"
        seal = read(f)
        require(
            seal["previous"] == previous
            and seal["files"]
            == {x + ".json": sha(R / (x + ".json")) for x in expected},
            "seal linkage",
        )
        time = datetime.fromisoformat(seal["utc"])
        require(utc is None or time >= utc, "timestamp order")
        previous, utc = sha(f), time
    for path, h in read(R / "spec.json")["code"].items():
        require(sha(B / path) == h, path)
    selection = read(B / "selection.json")
    sources = read(B / "sources.json")
    require(
        selection["source"] == sha(B / "acquire.py")
        and selection["roster"] == [[r["field"], r["file"]] for r in sources],
        "selection",
    )
    require(
        len({x["file"].split("_")[3] for x in sources}) == len(sources) == 192,
        "identities",
    )
    manifest = read(R / "manifest.json")
    d = read(R / "decisions.json")
    labels = read(R / "reveal.json")["truth"]
    summary = read(R / "summary.json")
    require(
        sha(R / "reveal.json") == manifest["labels"]
        and labels.keys() == d.keys() == manifest["inputs"].keys(),
        "label seal and matched decisions",
    )
    hosts = {x["index"]: {} for x in manifest["roster"] if "excluded" not in x}
    require(
        len(manifest["roster"]) == 192 and len(labels) == 4 * len(hosts), "enrollment"
    )
    for tag, (idx, kind) in labels.items():
        row = d[tag]
        calls = [row["baseline"], row["nominal"]["passed"], row["guarded"]["passed"]]
        require(not any(calls) or (row["anchor"] and calls[0]), "extra call")
        for name in ("nominal", "guarded"):
            if row[name]["passed"]:
                require(
                    row[name]["rank"] <= 2
                    and row[name]["events"] >= 3
                    and row[name]["score"] >= 5,
                    "conditions",
                )
        require(kind not in hosts[idx], "duplicate scenario")
        hosts[idx][kind] = calls

    def tab(group, reference):
        require(len(group) == reference["hosts"], "group size")
        for i, arm in enumerate(["baseline", "nominal", "guarded"]):
            counts = Counter()
            for c in group:
                for law in ("natural", "gap"):
                    yes = c[law + "_pair"][i]
                    no = c[law + "_single"][i]
                    counts[law + "_single"] += no
                    counts[law + "_pair"] += yes
                    counts[law + "_distinct"] += yes and not no
                    counts["reviews"] += int(yes) + int(no)
                counts["lost"] += (
                    c["natural_pair"][0]
                    and not c["natural_single"][0]
                    and (not c["natural_pair"][i] or c["natural_single"][i])
                )
                counts["gap_retained"] += c["gap_pair"][0] and c["gap_pair"][i]
                counts["removed"] += c["gap_single"][0] and not c["gap_single"][i]
            require(dict(counts) == reference[arm], arm)

    tab(list(hosts.values()), summary["overall"])
    for f, ref in summary["fields"].items():
        tab([c for k, c in hosts.items() if sources[k]["field"] == f], ref)
    b = summary["overall"]["baseline"]
    g = summary["overall"]["guarded"]
    k, n, p = g["lost"], b["natural_distinct"], summary["lost_upper"]
    require(
        isclose(
            sum(comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(k + 1)),
            0.025,
            abs_tol=1e-10,
        ),
        "loss bound",
    )
    gates = dict(
        coverage=len(hosts) >= 144
        and min(r["hosts"] for r in summary["fields"].values()) >= 30,
        natural=n >= 72 and p < 0.05,
        stress_single=b["gap_single"] >= 20 and summary["removed_lower"] > 0.5,
        stress_pair=b["gap_pair"] >= 30 and g["gap_retained"] >= 0.9 * b["gap_pair"],
        workload=g["reviews"] <= b["reviews"]
        and g["natural_single"] <= b["natural_single"],
    )
    require(
        summary["gates"] == gates
        and summary["challenge_pass"] == all(gates.values())
        and not summary["production_eligible"],
        "decision",
    )
    print("CoRoT", len(hosts), "hosts,", len(d), "challenge cases.", gates, flush=True)


def refit():
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp) / "records"
        env = dict(
            os.environ,
            RESULTS=str(dest),
            CHALLENGE_WORK=str(Path(tmp) / "private"),
            OMP_NUM_THREADS="1",
            OPENBLAS_NUM_THREADS="1",
            PYTHONDONTWRITEBYTECODE="1",
        )
        for op in ("lock", "commit", "run", "score"):
            subprocess.run(
                [sys.executable, "-B", "challenge.py", op, "--replay"],
                check=True,
                cwd=B,
                env=env,
            )
        for p in [
            "spec.json",
            "manifest.json",
            "decisions.json",
            "summary.json",
            "reveal.json",
        ]:
            require(sha(dest / p) == sha(R / p), p)
        print("CoRoT regenerated inputs, decisions and labels match their commitments.")


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument(
        "--refit",
        action="store_true",
        help="Use downloaded CoRoT FITS and locked dependencies",
    )
    args = opt.parse_args()
    validate()
    c = ROOT / "controls"
    require(
        json.loads(subprocess.check_output([sys.executable, "-I", "audit.py"], cwd=c))
        == read(c / "summary.json"),
        "paired controls",
    )
    print("Spent control counts reproduced.", flush=True)
    subprocess.run([sys.executable, "-I", "check.py"], cwd=ROOT / "motion", check=True)
    if args.refit:
        refit()
