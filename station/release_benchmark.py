"""Build a deterministic CPU replay from audited detector sources and verified receipts."""

import ast
import hashlib
import json
import sys
import zipfile
from pathlib import Path

from benchmark import decision
from common import DATA, HERE, fb, sha

KIT = HERE / "benchmark"
PANEL = DATA / "panel"


def read(p):
    return json.loads(p.read_bytes())


def put(path, obj):
    path.write_text(
        json.dumps(obj, allow_nan=False, sort_keys=True, separators=(",", ":")) + "\n"
    )


def extract(src, header, names):
    sections = [header]
    for f in ast.parse(src).body:
        if (
            isinstance(f, ast.Assign)
            and isinstance(f.targets[0], ast.Name)
            and f.targets[0].id in names
        ):
            sections.append(ast.get_source_segment(src, f))
        if isinstance(f, ast.FunctionDef) and f.name in names:
            decorators = "".join(
                "@" + ast.get_source_segment(src, d) + "\n" for d in f.decorator_list
            )
            sections.append(decorators + ast.get_source_segment(src, f))
    if len(sections) != len(names) + 1:
        raise ValueError("Detector interface changed")
    return "\n\n".join(sections) + "\n"


def code(out, protocol):
    for name in (
        "run.py",
        "holdout.json",
        "replay.py",
        "decision.py",
        "period_rank.py",
        "requirements.txt",
        "LICENSE",
    ):
        (out / name).write_bytes((KIT / name).read_bytes())
    numpy = "import numpy as np\n"
    for name, header, functions in [
        (
            "gpu",
            "from concurrent.futures import ThreadPoolExecutor\nfrom functools import lru_cache\nfrom astropy.timeseries import BoxLeastSquares\nimport transit",
            ["fit_pool", "refine"],
        ),
        ("transit", "", ["PARAMS", "depth", "events", "estimate"]),
        ("follow", "import transit", ["shape_stats"]),
        ("screen", "import transit, gpu, science", ["evaluate"]),
        ("science", "from scipy.optimize import least_squares", ["refine_ephemeris"]),
    ]:
        path = DATA / "versions" / fb.identity(protocol["sources"]) / (name + ".py")
        if sha(path) != protocol["sources"][path.name]:
            raise ValueError("Changed source " + name)
        src = path.read_text()
        (out / path.name).write_text(extract(src, numpy + header, functions))
        if name == "science":
            alt = src.replace(
                "abs(period / p - 1) > 0.00005", "abs(period / p - 1) > 0.00020"
            )
            if hashlib.sha256(alt.encode()).hexdigest() != protocol["variant"]:
                raise ValueError("Changed variant")
            (out / "wide.py").write_text(extract(alt, numpy + header, functions))
    if sha(out / "run.py") != protocol["sources"]["run.py"]:
        raise ValueError("Changed injection")


def development(row, entry, folder, versions):
    k = row["kepid"]
    if entry is None:
        tag = (versions[0] / (k + ".excluded")).read_text().strip()
        doc = fb.read(versions[0] / (tag + ".json"))
        if doc["star"] != row:
            raise ValueError(k)
        return dict(excluded=doc["reason"]), {}
    rec = fb.read(folder / (entry + ".json"))
    source = next(p for p in versions if (p / (k + ".done")).exists())
    tag = (source / (k + ".done")).read_text().strip()
    doc = fb.read(source / (tag + ".json"))
    if rec["precursor"] != tag or rec["kic"] != k:
        raise ValueError(k)
    props, ref = {}, {}
    for case in rec["cases"]:
        old = fb.read(source / (case["original"] + ".json"))
        key = dict(old["key"], detector="baseline")
        tag = (source / fb.identity(key)).read_text().strip()
        base = fb.read(source / (tag + ".json"))
        if base["key"] != key or key["star"] != row or key["files"] != doc["files"]:
            raise ValueError(k)
        name = case["kind"]
        props[name] = dict(peaks=case["peaks"], early_bls=base["measurement"]["period"])
        ref[name] = dict(
            fits=[old["measurement"], case["after"]["measurement"]],
            passes=[old["hit"], case["after"]["hit"]],
        )
    return dict(files=doc["files"], proposals=props), ref


def build(out, development_only=False):
    out.mkdir(parents=True, exist_ok=False)
    policy = read(KIT / "holdout.json")
    status = read(PANEL / "status.json")
    roster = fb.read(PANEL / (policy["manifest"] + ".json"))["controls"]
    versions = [PANEL / v for v in (status["version"], *status["reused"])]
    t = DATA / "timing-trial"
    trial = fb.read(t / (policy["development_digest"] + ".json"))
    folder = t / fb.identity(trial["protocol"])
    code(out, trial["protocol"])
    if not development_only:
        h = DATA / "blind-timing"
        seal = read(h / "status.json")["digest"]
        report = fb.read(h / (seal + ".json"))
        runner = fb.read(h / (report["runner"] + ".json"))
        if (
            report["protocol"] != policy
            or runner["worker"] != sha(HERE / "blind_timing.py")
            or runner["score"] != sha(out / "decision.py")
            or report["lock"]["policy"] != sha(out / "holdout.json")
            or runner["lock"] != fb.identity(report["lock"])
        ):
            raise ValueError("Invalid decision receipt")
        prior = set(report["lock"]["prior"])
    panel, reference, hold = [], {}, []
    for star in roster:
        k = star["kepid"]
        row = {key: star[key] for key in ("kepid", "koi_disposition", "koi_period")}
        if "matched_to" in star:
            row.update(matched_to=star["matched_to"])
        if star["reserved"]:
            if development_only:
                continue
            val = fb.read(h / (report["index"][k] + ".json"))
            if (
                val["kepid"] != k
                or val["runner"] != report["runner"]
                or val["group"] != star["koi_disposition"]
            ):
                raise ValueError(k)
            hold.append(val)
            row.update(split="holdout", prior=k in prior)
            if "excluded" in val:
                row.update(excluded=val["excluded"])
            else:
                row.update(
                    files=val["files"],
                    proposals={
                        n: dict(peaks=v["peaks"])
                        for n, v in val["measurements"].items()
                    },
                )
                reference[k] = {
                    n: dict(fits=v["fits"], passes=val["cases"][n])
                    for n, v in val["measurements"].items()
                }
        else:
            props, ref = development(star, trial["index"].get(k), folder, versions)
            row.update(split="development", **props)
            if ref:
                reference[k] = ref
        if "files" in row:
            row["files"] = [
                {n: f[n] for n in ("url", "quarter", "sha256")} for f in row["files"]
            ]
        panel.append(row)
    if len({row["kepid"] for row in panel}) != len(panel):
        raise ValueError("Duplicate host")
    put(out / "panel.json", panel)
    put(out / "reference.json", reference)
    if not development_only:
        if decision.decide(policy, hold, prior) != report["result"]:
            raise ValueError("Verdict mismatch")
        put(out / "verdict.json", report["result"])
        put(
            out / "ranking.json",
            read(
                DATA / "timing-trial" / (policy["development_digest"] + ".ranking.json")
            ),
        )
        put(
            out / "origin.json",
            dict(
                seal=seal,
                lock=report["lock"],
                runner=runner,
                protocol=trial["protocol"],
            ),
        )
        (out / "README.md").write_bytes((KIT / "REPLAY.md").read_bytes())
    put(out / "checksums.json", {p.name: sha(p) for p in out.iterdir()})
    if not development_only:
        with zipfile.ZipFile(out.with_suffix(".zip"), "w") as z:
            for p in sorted(out.iterdir()):
                z.writestr(
                    zipfile.ZipInfo("forbit-replay/" + p.name),
                    p.read_bytes(),
                    compress_type=zipfile.ZIP_DEFLATED,
                )
        put(
            out.with_suffix(".json"),
            dict(
                seal=seal,
                ranking=read(out / "ranking.json"),
                sha256=sha(out.with_suffix(".zip")),
            ),
        )


if __name__ == "__main__":
    build(Path(sys.argv[1]), "--development" in sys.argv)
