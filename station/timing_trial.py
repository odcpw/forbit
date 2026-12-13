"""Finite paired replay. No archive downloads, reserve access or live detector changes."""

import fcntl
import importlib.util
import json
from pathlib import Path
import tempfile
import time
from types import SimpleNamespace

from scipy.stats import binomtest

from common import DATA, HERE, archive_sources, atomic_write, fb, sha, utc, write_json
import gpu
import nullsearch
import panel
from benchmark import run

ROOT = DATA / "timing-trial"


def load(path):
    spec = importlib.util.spec_from_file_location("trial_" + path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def evaluators():
    """Isolate a one-constant change from the running, versioned survey and nulls."""
    original = HERE / "science.py"
    raw = original.read_text()
    guard = "abs(period / p - 1) > 0.00005"
    if raw.count(guard) != 1:
        raise ValueError("Check the timing protocol against the new detector")
    with tempfile.TemporaryDirectory() as temp:
        alternate = Path(temp) / "wide.py"
        alternate.write_text(raw.replace(guard, guard.replace("0.00005", "0.00020")))
        narrow, wide = (load(HERE / "screen.py") for _ in range(2))
        wide.science = load(alternate)
        return narrow, wide, sha(alternate)


def compare(row, doc, folder, detectors):
    a = panel.load_curve(row, doc["files"])
    cases = []
    for kind, data, truth in run.cases(row, a):
        key = dict(
            version=folder.name,
            star=row,
            files=doc["files"],
            kind=kind,
            detector="station_detector",
            seed=run.SEED,
        )
        old = (folder / fb.identity(key)).read_text().strip()
        prior = fb.read(folder / (old + ".json"))
        if prior["key"] != key or prior["expected_period"] != (truth or None):
            raise ValueError("Wrong comparison case")
        peaks, _, _ = gpu.survey(data[:, data[4] <= 11])
        initial = gpu.refine(data, peaks)
        outcomes = []
        for evaluator in detectors:
            # Each method starts from the same early BLS fit, never a polished result.
            evaluator.gpu = SimpleNamespace(refine=lambda data, peaks: initial)
            result = evaluator.evaluate(data, peaks, polish=True)
            hit = not result["flags"]
            if kind in ("PLANET", "CONFIRMED"):
                hit = hit and abs(result["period"] / truth - 1) < run.TOLERANCE
            outcomes.append(
                dict(
                    hit=bool(hit),
                    measurement={k: result[k] for k in prior["measurement"]},
                )
            )
        if any(prior[k] != v for k, v in outcomes[0].items()):
            raise ValueError(f"Baseline failed to reproduce {row['kepid']} {kind}")
        cases.append(
            dict(
                kind=kind,
                original=old,
                before=prior["hit"],
                after=outcomes[1],
                expected=truth or None,
                peaks=peaks,
                initial=initial["best"],
            )
        )
    return cases


def summary(saved):
    pairs = {}
    for doc in saved:
        for case in doc["cases"]:
            v = pairs.setdefault(
                case["kind"], dict(n=0, original=0, wider=0, gained=0, lost=0)
            )
            a, b = case["before"], case["after"]["hit"]
            v["n"] += 1
            v["original"] += a
            v["wider"] += b
            v["gained"] += b and not a
            v["lost"] += a and not b
    for v in pairs.values():
        n = v["gained"] + v["lost"]
        v["paired_p"] = binomtest(v["gained"], n).pvalue if n else 1.0
    return pairs


def main():
    ROOT.mkdir(exist_ok=True)
    lock = (ROOT / "trial.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    status = json.loads((panel.ROOT_DIR / "status.json").read_bytes())
    if status["state"] != "Evaluation complete" or status["failures"]:
        raise ValueError("Panel incomplete")
    roster = fb.read(panel.ROOT_DIR / (status["manifest"] + ".json"))
    current = panel.ROOT_DIR / status["version"]
    folders = [current, *(panel.ROOT_DIR / key for key in status["reused"])]
    narrow, wide, variant = evaluators()
    methods = archive_sources(
        [
            Path(__file__),
            HERE / "benchmark/run.py",
            HERE.parent / "engine/transit.py",
            *[
                HERE / s
                for s in (
                    "panel.py",
                    "gpu.py",
                    "screen.py",
                    "follow.py",
                    "science.py",
                    "fold.cu",
                )
            ],
        ]
    )
    key = dict(
        panel=status["version"],
        manifest=status["manifest"],
        sources=methods,
        versions=fb.versions(),
        variant=variant,
        ppm=[50, 200],
    )
    version = fb.identity(key)
    folder = ROOT / version
    folder.mkdir(exist_ok=True)
    saved, index = [], {}
    excluded = 0
    for row in roster["controls"]:
        if row["reserved"]:
            continue
        kic = row["kepid"]
        if panel.checkpoint(current, row, ".excluded"):
            excluded += 1
            continue
        for src in folders:
            doc = panel.checkpoint(src, row, ".done")
            if doc:
                break
        if not doc or kic in index:
            raise ValueError("Missing or duplicated panel host")
        panel.verify_previous(src, row, doc)
        precursor = fb.identity(doc)
        ptr = folder / (kic + ".done")
        if ptr.exists():
            entry = fb.read(folder / (ptr.read_text().strip() + ".json"))
            if (
                entry["version"] != version
                or entry["precursor"] != precursor
                or entry["kic"] != kic
            ):
                raise ValueError("Changed paired checkpoint")
        else:
            while not nullsearch.cool():
                time.sleep(60)
            entry = dict(
                kic=kic,
                version=version,
                precursor=precursor,
                cases=compare(row, doc, src, (narrow, wide)),
            )
            digest = fb.identity(entry)
            write_json(folder / (digest + ".json"), entry)
            atomic_write(ptr, digest.encode())
        saved.append(entry)
        index[kic] = fb.identity(entry)
        if len(index) % 25 == 0 or len(index) == 1:
            print(utc(), len(index), "paired hosts", flush=True)
    if len(saved) != status["completed"] or excluded != status["excluded"]:
        raise ValueError("Incomplete pairing")
    pairs = summary(saved)
    if {
        r["kind"]: (r["n"], r["hits"])
        for r in status["rates"]
        if r["detector"] == "station_detector"
    } != {k: (v["n"], v["original"]) for k, v in pairs.items()}:
        raise ValueError("Panel totals changed")
    report = dict(
        protocol=key,
        index=index,
        pairs=pairs,
        hosts=len(index),
        excluded=excluded,
        reserved=status["reserved"],
    )
    result = fb.identity(report)
    write_json(ROOT / (result + ".json"), report)
    write_json(
        ROOT / "status.json", dict(digest=result, panel=status["version"], stamp=utc())
    )
    print(result, pairs)


if __name__ == "__main__":
    main()
