"""One locked holdout. Fit once per host, resume transport failures, unseal only at completion."""

from collections import Counter
import fcntl
import json
from pathlib import Path
import time
from types import SimpleNamespace

from benchmark import decision, run
from common import DATA, HERE, atomic_write, fb, sha, utc, write_json
import gpu
import nullsearch
import panel
import timing_trial

ROOT = DATA / "blind-timing"
POLICY = HERE / "benchmark/holdout.json"
LOCK = "83485a991f29b6347e674f34c5b50354bee501e4b7a0dc0654cadb9c462ce1f5"


def inputs(k):
    # Only accept prepositioned verified archive products, never query survey outcomes.
    files = []
    for start in (9, 12):
        count = 0
        for q in range(start, start + 3):
            key = k.zfill(9)
            name = f"kplr{key}-{panel.DATES[q - 9]}_llc.fits"
            path = panel.CACHE / name
            missing = panel.CACHE / (name + ".404")
            if missing.exists():
                if path.exists() or missing.read_bytes() != b"404":
                    raise ValueError("Conflicting archive receipts")
                continue
            if not path.exists():
                return None
            panel.validate_quarter(path.read_bytes(), k, q)
            files.append(panel.fetch(k, q))
            count += 1
            if count == 2:
                break
        if count != 2:
            raise panel.MissingQuarters("missing quarters")
    return files


def measure(row, files, evaluators):
    try:
        a = panel.load_curve(row, files)
    except panel.CoverageError:
        return dict(excluded="coverage")
    scores = {}
    measurements = {}
    for kind, data, truth in run.cases(row, a):
        peaks, _, _ = gpu.survey(data[:, data[4] <= 11])
        initial = gpu.refine(data, peaks)
        fits = []
        for detector in evaluators:
            detector.gpu = SimpleNamespace(refine=lambda a, p, fit=initial: fit)
            result = detector.evaluate(data, peaks, polish=True)
            fits.append(
                {
                    k: result[k]
                    for k in (
                        "period",
                        "epoch",
                        "hours",
                        "training",
                        "holdout",
                        "flags",
                    )
                }
            )
        measurements[kind] = dict(
            peaks=peaks, initial=initial["best"], fits=fits, truth=truth
        )
        scores[kind] = [
            bool(
                not f["flags"]
                and (
                    kind not in ("CONFIRMED", "PLANET")
                    or abs(f["period"] / truth - 1) < run.TOLERANCE
                )
            )
            for f in fits
        ]
    return dict(cases=scores, measurements=measurements)


def setup():
    lock = fb.read(ROOT / (LOCK + ".json"))
    policy = json.loads(POLICY.read_bytes())
    if (
        (ROOT / "lock").read_text().strip() != LOCK
        or sha(POLICY) != lock["policy"]
        or lock["manifest"] != policy["manifest"]
    ):
        raise ValueError("Prespecification changed")
    dev = fb.read(timing_trial.ROOT / (policy["development_digest"] + ".json"))
    old = dev["protocol"]
    paths = [
        Path(timing_trial.__file__),
        HERE / "benchmark/run.py",
        HERE.parent / "engine/transit.py",
        *[
            HERE / k
            for k in (
                "panel.py",
                "gpu.py",
                "screen.py",
                "follow.py",
                "science.py",
                "fold.cu",
            )
        ],
    ]
    a, b, digest = timing_trial.evaluators()
    if (
        old["sources"] != {p.name: sha(p) for p in paths}
        or old["versions"] != fb.versions()
        or digest != old["variant"]
        or policy["ppm"] != old["ppm"]
        or lock["manifest"] != old["manifest"]
    ):
        raise ValueError("Timing detector changed")
    manifest = fb.read(panel.ROOT_DIR / (lock["manifest"] + ".json"))
    pilot = json.loads((HERE / "benchmark/controls.json").read_bytes())
    roster = [v for v in manifest["controls"] if v["reserved"]]
    ids = {v["kepid"] for v in roster}
    if (
        len(ids) != len(roster)
        or ids.intersection(dev["index"])
        or ids.intersection(str(i["kepid"]) for i in pilot["controls"])
        or any(i.get("matched_to", i["kepid"]) not in ids for i in roster)
        or Counter(i["koi_disposition"] for i in roster) != policy["cohorts"]
    ):
        raise ValueError("Holdout overlap or unexpected selection")
    code = dict(
        worker=sha(Path(__file__)), score=sha(Path(decision.__file__)), lock=LOCK
    )
    ptr = ROOT / "runner"
    if not ptr.exists():
        write_json(ROOT / (fb.identity(code) + ".json"), code)
        atomic_write(ptr, fb.identity(code).encode())
    if ptr.read_text() != fb.identity(code):
        raise ValueError("Do not rerun the reserve with revised methods")
    return policy, lock, roster, (a, b), fb.identity(code)


def main():
    handle = (ROOT / "worker.lock").open("a")
    fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    if (ROOT / "status.json").exists():
        print("Already unsealed")
        return
    policy, lock, roster, detectors, runner = setup()
    panel.CACHE = ROOT / "lightcurves"
    rows = []
    index = {}
    for row in roster:
        k = row["kepid"]
        ptr = ROOT / (k + ".done")
        if not ptr.exists():
            try:
                files = inputs(k)
                while files is None:
                    time.sleep(10)
                    files = inputs(k)
            except panel.MissingQuarters:
                files = []
            if files:
                while not nullsearch.cool():
                    time.sleep(60)
                result = measure(row, files, detectors)
            else:
                result = dict(excluded="missing quarters")
            entry = dict(
                runner=runner,
                kepid=k,
                group=row["koi_disposition"],
                files=files,
                **result,
            )
            key = fb.identity(entry)
            write_json(ROOT / (key + ".json"), entry)
            atomic_write(ptr, key.encode())
        key = ptr.read_text().strip()
        doc = fb.read(ROOT / (key + ".json"))
        if (
            doc["runner"] != runner
            or doc["kepid"] != k
            or doc["group"] != row["koi_disposition"]
        ):
            raise ValueError("Inconsistent seal")
        rows.append(doc)
        index[k] = key
        if len(rows) % 10 == 0:
            print(utc(), len(rows), "sealed", flush=True)
    result = decision.decide(policy, rows, set(lock["prior"]))
    report = dict(result=result, index=index, protocol=policy, lock=lock, runner=runner)
    digest = fb.identity(report)
    write_json(ROOT / (digest + ".json"), report)
    write_json(ROOT / "status.json", dict(digest=digest, stamp=utc()))
    print("Completed", digest)


if __name__ == "__main__":
    main()
