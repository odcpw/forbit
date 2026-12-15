"""External replication of the round-six fixed-clock experiment, without a station."""

import argparse
import csv
import os
import platform
import re
import secrets
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import astropy
import numpy as np
import scipy
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve()
BASE = HERE.parents[2]
SIX = BASE / "round-six/transit"
sys.path.insert(0, str(SIX))
import design
import score
import trial
import validate
from design import LIMIT, PER_RUN, require
from enroll import retained, vectors
from expand import collect, load, sha
from population import extract, scenes
from trial import write
from validate import digest

ORIGINAL = design.RUNS
SPENT = collect.OLD + ORIGINAL
DEMO = [f"mock{i}" for i in range(7)]
ENTRY = "experiment.json"


def scope(runs):
    if runs == DEMO:
        return "synthetic_pipeline_check"
    if runs == list(ORIGINAL):
        return "same_runs_overlap_unresolved"
    require(
        len(set(runs)) == len(runs) == 7
        and all(re.fullmatch(r"[LIS]R[ac]\d\d", k) and k not in SPENT for k in runs),
        "need seven distinct new CoRoT runs, excluding all spent runs",
    )
    return "different_runs_requires_external_audit"


def method():
    hashes = validate.files()
    require(hashes == load(SIX / "lock.json")["files"], "round-six method changed")
    return hashes


def history(path):
    with path.open() as fp:
        rows = csv.reader(fp)
        require(next(rows, []) == ["corotid", "ra", "dec"], "prior CSV header")
        data = [(int(uid), float(a), float(d)) for uid, a, d in rows]
    require(all(uid > 0 for uid, _, _ in data), "invalid prior ID")
    xyz = vectors([(a, d) for _, a, d in data]) if data else np.empty((0, 3))
    return {u for u, _, _ in data}, cKDTree(xyz)


def acquire(root, args):
    method()
    runs = args.runs or list(ORIGINAL)
    require(not args.runs or scope(runs).startswith("different"), "spent run")
    require(not root.is_relative_to(BASE.parent), "store data outside the repository")
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    prior = root / "prior.csv"
    if args.first_use:
        with prior.open("x") as fp:
            fp.write("corotid,ra,dec\n")
    history(prior)
    selection = {"runs": runs, "prior": sha(prior), "kit": sha(HERE)}
    if (root / ENTRY).exists():
        require(load(root / ENTRY) == selection, "cannot replace preregistered inputs")
    else:
        require(not (root / "archive").exists(), "need a fresh working directory")
        write(root / ENTRY, selection)
    # Configure this process's public archive collector. It commits a salted
    # sample before retrieving any flux. No downloading during later stages.
    collect.PER_RUN = LIMIT
    if args.runs:
        collect.OLD = SPENT
        collect.RUNS = tuple(runs)
    collect.main(root / "archive", False)
    print("Archive commitment", archive_digest(root))


def archive_digest(root):
    return digest([load(root / ENTRY), sha(root / "archive/inventory.json")])


def enroll(root, runs):
    if runs == DEMO:
        rows = [{"uid": i + 1, "run": run} for i, run in enumerate(runs * PER_RUN)]
        excluded = {}
    else:
        folder = root / "archive"
        prior = root / "prior.csv"
        require(
            load(root / ENTRY) == {"runs": runs, "prior": sha(prior), "kit": sha(HERE)},
            "study inputs changed",
        )
        collect.PER_RUN = LIMIT
        if runs != list(ORIGINAL):
            collect.OLD = SPENT
            collect.RUNS = tuple(runs)
        collect.main(folder, True)
        rows = load(folder / "inventory.json")["rows"]
        ids, tree = history(prior)
        require(len({x["uid"] for x in rows}) == len(rows), "duplicate physical host")
        for row in rows:
            if row["uid"] in ids:
                row["status"] = "prior_id"
        # Use the unchanged spatial filter by mapping actual runs onto its seven slots.
        slot = dict(zip(runs, ORIGINAL, strict=True))
        for row in rows:
            row["run"] = slot[row["run"]]
        groups, excluded = retained(rows, tree)
        rows = [
            {**r, "run": run}
            for run, key in slot.items()
            for r in groups[key][:PER_RUN]
        ]
    counts = dict(Counter(r["run"] for r in rows))
    require(
        counts == dict.fromkeys(runs, PER_RUN),
        f"abstain before injection, available {counts}",
    )
    design.authorize(
        {
            key: [r["uid"] for r in rows if r["run"] == run]
            for key, run in zip(ORIGINAL, runs, strict=True)
        }
    )
    return rows, {"entered": counts, "excluded": excluded}


def background(root, row, demo):
    if demo:
        rng = np.random.default_rng(row["uid"])
        t = np.arange(0, 81, 1536 / 86400)
        use = (rng.random(len(t)) > 0.05) & ((t % 14) > 0.22)
        y = 0.001 * np.sin(2 * np.pi * t / rng.uniform(3, 19)) + rng.normal(
            0, 0.0015, len(t)
        )
        return t[use], y[use]
    path = root / "archive/fits" / row["file"]
    require(row["sha256"] == sha(path), "file changed")
    return extract(path)


def generate(root, out, expected, demo=False, replay=False):
    frozen = method()
    runs = DEMO if demo else load(root / ENTRY)["runs"]
    mode = scope(runs)
    require(demo == (runs == DEMO), "wrong input mode")
    if not demo:
        require(archive_digest(root) == expected, "wrong archive commitment")
    rows, admission = enroll(root, runs)
    backgrounds = [background(root, row, demo) for row in rows]
    require(
        len({collect.sha(y.tobytes()) for _, y in backgrounds}) == len(rows),
        "duplicated normalized flux",
    )
    if not demo:
        require(archive_digest(root) == expected, "archive changed during enrollment")
    folder = out / "anonymous"
    inputs = folder / "inputs"
    inputs.mkdir(parents=True, exist_ok=False)
    key = root / "draws.json"
    if replay:
        seeds = load(key)
    else:
        seeds = [
            digest(["offline-demo", i]) if demo else secrets.token_hex(32)
            for i in range(len(rows))
        ]
        write(key, seeds)
    require(len(set(seeds)) == len(rows) == len(seeds), "invalid seeds")
    cases, labels = {}, []
    with tempfile.TemporaryDirectory(dir=out) as scratch:
        tmp = Path(scratch)
        for row, seed, series in zip(rows, seeds, backgrounds, strict=True):
            generator = scenes(int(seed, 16), *series)
            tags = []
            for kind in ("natural_single", "natural_pair"):
                role, data = next(generator)
                tag = digest([seed, kind])[:32]
                require(kind == role and tag not in cases, "bad assignment")
                path = tmp / (tag + ".npz")
                np.savez(path, **data)
                cases[tag] = sha(path)
                tags.append(tag)
            labels.append([row["run"], *tags])
        # Transfer in opaque order so the sibling cases aren't adjacent in creation order.
        for source in sorted(tmp.iterdir()):
            dest = inputs / source.name
            dest.write_bytes(source.read_bytes())
            os.utime(dest, (946684800, 946684800))
    lock = {
        "files": frozen,
        "kit": sha(HERE),
        "admission": admission,
        "scope": mode,
        "runs": runs,
        "production_eligible": False,
        "freshness_certified": False,
        "labels": digest(sorted(labels)),
        "cases": digest(cases),
        "seeds": digest(seeds),
        "roster": digest(rows),
        "selection": expected,
        "versions": [
            platform.python_version(),
            np.__version__,
            scipy.__version__,
            astropy.__version__,
        ],
    }
    write(out / "labels.json", sorted(labels))
    write(folder / "cases.json", cases)
    write(folder / "lock.json", lock)
    print("Input commitment", digest(lock), flush=True)


def check(folder, expected, stage):
    lock = load(folder / "lock.json")
    require(
        lock["kit"] == sha(HERE)
        and lock["files"] == method()
        and lock["scope"] == scope(lock["runs"]),
        "changed code or study",
    )
    require(
        lock["admission"]["entered"] == dict.fromkeys(lock["runs"], PER_RUN),
        "incomplete run",
    )
    if stage == "score":
        require(digest(lock) == expected, "wrong input commitment")
        score.score(folder)
        print("Decision commitment", digest(load(folder / "sealed.json")))
        return
    require(
        digest(load(folder / "sealed.json")) == expected, "wrong decision commitment"
    )
    # Only the names of the seven equally sized strata change for a transfer.
    validate.RUNS = tuple(lock["runs"])
    if stage == "open":
        trial.reveal(folder)
    require(
        validate.evaluate(folder) == load(folder / "result.json"), "result mismatch"
    )
    print("Verified", lock["scope"], "No deployment authorization.")


def reproduce(root, demo):
    existing = root / "anonymous"
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        new = Path(tmp) / "anonymous"
        generate(root, Path(tmp), load(existing / "lock.json")["selection"], demo, True)
        for step, record in (("score", "lock.json"), ("open", "sealed.json")):
            require(
                sha(new / record) == sha(existing / record), "replay commitment changed"
            )
            subprocess.run(
                [
                    sys.executable,
                    "-BI",
                    str(HERE),
                    step,
                    str(new),
                    digest(load(existing / record)),
                ],
                check=True,
                stdout=subprocess.DEVNULL if demo else None,
            )
        for file in ("votes.tsv", "result.json"):
            require(sha(new / file) == sha(existing / file), "non-reproducible result")
    print("Input, blind decisions, paired ledger and full result reproduced.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    stages = parser.add_subparsers(dest="stage", required=True)
    stages.add_parser("demo")
    for name in ("acquire", "generate", "score", "open", "verify", "replay"):
        p = stages.add_parser(name)
        p.add_argument("directory", type=Path)
        if name == "acquire":
            p.add_argument("--first-use", action="store_true")
            p.add_argument("--runs", nargs=7)
        if name in ("generate", "score", "open", "verify"):
            p.add_argument("commitment")
    a = parser.parse_args()
    os.umask(0o077)
    if a.stage == "demo":
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            generate(root, root, None, True)
            folder = root / "anonymous"
            for step, record in (("score", "lock.json"), ("open", "sealed.json")):
                subprocess.run(
                    [
                        sys.executable,
                        "-BI",
                        str(HERE),
                        step,
                        str(folder),
                        digest(load(folder / record)),
                    ],
                    check=True,
                    stdout=subprocess.DEVNULL,
                )
            print(
                "Synthetic 1,050-host check completed. Replaying 2,100 cases.",
                flush=True,
            )
            reproduce(root, True)
        print("Synthetic demonstration only. No observational result.")
    else:
        root = a.directory.resolve()
        if a.stage != "verify":
            require(
                not root.is_relative_to(BASE.parent),
                "keep inputs outside this repository",
            )
        if a.stage == "acquire":
            acquire(root, a)
        elif a.stage == "generate":
            generate(root, root, a.commitment)
        elif a.stage == "replay":
            reproduce(root, False)
        else:
            check(root, a.commitment, a.stage)


if __name__ == "__main__":
    main()
