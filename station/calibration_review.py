"""Read completed controls and paired outcomes without changing either search."""

import json
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path

import numpy as np
import window_calibration

from common import DATA, fb, sha, utc, write_json

REPORT = DATA / "lab" / "calibration.json"


def panel_results(status):
    """Resolve only active hosts with a completed pair. Never read the reserve."""
    root = DATA / "panel"
    roster = fb.read(root / (status["manifest"] + ".json"))
    hosts = {v["kepid"]: v for v in roster["controls"] if not v["reserved"]}
    paired = {}
    measures = {}
    for version in [status["version"], *status["reused"]]:
        folder = root / version
        for k, row in hosts.items():
            ptr = folder / (k + ".done")
            if not ptr.exists() or k in paired:
                continue
            doc = fb.read(folder / (ptr.read_text().strip() + ".json"))
            if doc["star"] != row or doc["version"] != version:
                raise ValueError("Wrong benchmark host")
            paired[k] = doc
        for path in folder.glob("*.json"):
            if path.name == "status.json":
                continue
            saved = fb.read(path)
            key = saved.get("key")
            if (
                not key
                or key["kind"] not in ("CONFIRMED", "PLANET")
                or key["detector"] != "station_detector"
            ):
                continue
            k = key["star"]["kepid"]
            if k not in paired or paired[k]["version"] != version:
                continue
            if (
                key["version"] != version
                or key["star"] != hosts[k]
                or key["files"] != paired[k]["files"]
                or (folder / fb.identity(key)).read_text().strip() != path.stem
            ):
                raise ValueError("Unverified benchmark measurement")
            measures[k, key["kind"]] = saved
    if len(paired) != status["completed"]:
        raise ValueError("Panel completion mismatch")
    return {kind: misses(kind, paired, measures) for kind in ("CONFIRMED", "PLANET")}


def misses(kind, paired, measures):
    reasons = Counter()
    flags = Counter()
    comparison = Counter()
    cases = []
    for k, doc in paired.items():
        hit = {d: h for name, d, h in doc["results"] if name == kind}
        if not hit:
            continue
        record = measures[k, kind]
        if hit["station_detector"] != record["hit"]:
            raise ValueError("Mismatched panel outcome")
        comparison[
            "both"
            if record["hit"] and hit["baseline"]
            else "station_only"
            if record["hit"]
            else "baseline_only"
            if hit["baseline"]
            else "neither"
        ] += 1
        if record["hit"]:
            continue
        m = record["measurement"]
        ratio = m["period"] / record["expected_period"]
        # Descriptive bins only. Count the original detector's decision without rescoring it.
        if abs(ratio - 1) < 0.0002:
            reason = "At target period, vetoed"
        elif abs(ratio - 1) < 0.01:
            reason = "Within 1% of target"
        elif min(abs(ratio / a - 1) for a in (0.5, 2)) < 0.01:
            reason = "Half or double period"
        else:
            reason = "Other period"
        flags.update(m["flags"])
        reasons[reason] += 1
        cases.append(
            dict(
                kic=k,
                truth=record["expected_period"],
                period=m["period"],
                reason=reason,
                flags=m["flags"],
                baseline=hit["baseline"],
            )
        )
    return dict(
        missed=len(cases), reasons=reasons, flags=flags, paired=comparison, cases=cases
    )


def tail_diagnostic(check, held):
    family = ("shift", "block").index(check["family"])
    band = [[0.7, 60], [60, 300]].index(check["period_days"])
    threshold = check["checkpoint"]
    hits = []
    for doc in held:
        q = doc["result"]
        scores = np.asarray(q["maxima"])[:, family, band]
        hits.append((int((scores > threshold).sum()), q["kic"], len(scores)))
    hits.sort(reverse=True)
    counts = np.array([n / runs for n, _, runs in hits])
    if not np.isclose(counts.mean(), check["observed"], rtol=1e-8, atol=1e-12):
        raise ValueError("Validation snapshot mismatch")
    total = sum(row[0] for row in hits)
    return dict(
        **check,
        exceedances=total,
        contributing=sum(n > 0 for n, _, _ in hits),
        top=[dict(kic=k, hits=n, draws=runs) for n, k, runs in hits[:3] if n],
        without_top=float(counts[1:].mean()),
        without_three=float(counts[3:].mean()),
        top_three_share=sum(n for n, _, _ in hits[:3]) / total if total else None,
    )


def noise_results(status, records):
    by_cohort = defaultdict(list)
    random = Counter()
    selected = Counter()
    for record in sorted(records, key=lambda x: x["created"]):
        if fb.identity(record["source"]) != status["version"]:
            raise ValueError("Different control engine")
        if record["held"]:
            by_cohort[record["cohort"]].append(record)
        for audit in record["result"]["audits"]:
            counts = random if audit["random"] else selected
            counts["n"] += 1
            passed = [name for name, b in audit["branches"].items() if not b["flags"]]
            counts["survived"] += int(bool(passed))
            counts["long"] += int("extended" in passed)
    checks = []
    for m in status["model_checks"]:
        if "checkpoint" in m:
            held = by_cohort[m["cohort"]][: m["held_out_hosts"]]
            if len(held) != m["held_out_hosts"]:
                raise ValueError("Incomplete holdout")
            checks.append(tail_diagnostic(m, held))
    return dict(
        hosts=len(records),
        random=random,
        selected=selected,
        checks=checks,
        unvalidated=len(status["model_checks"]) - len(checks),
    )


def refresh():
    """Recompute once per checkpoint. A stored report is never used for promotion."""
    source = fb.identity([sha(Path(__file__)), window_calibration.METHOD])
    prior = json.loads(REPORT.read_bytes()) if REPORT.exists() else {}
    if prior.get("source") != source:
        prior = {}
    panel = DATA / "panel/status.json"
    noise = DATA / "null-search/status.json"
    doc = dict(prior, source=source)
    if panel.exists():
        v = json.loads(panel.read_bytes())
        if v["state"] == "Evaluation complete" and v["version"] != prior.get(
            "panel_version"
        ):
            results = panel_results(v)
            cases = {k: val.pop("cases") for k, val in results.items()}
            full = dict(
                version=v["version"], manifest=v["manifest"], source=source, cases=cases
            )
            digest = fb.identity(full)
            write_json(REPORT.parent / (digest + ".json"), full)
            doc.update(panel=results, panel_version=v["version"], misses=digest)
    if noise.exists():
        v = json.loads(noise.read_bytes())
        key = fb.identity(
            [
                v["version"],
                v["model_checks"],
                v["hosts"] // 50,
                v["state"] == "Waiting or sample complete",
            ]
        )
        if key != prior.get("noise_key") and v["hosts"]:
            path = noise.parent / (v["version"] + ".sqlite")
            with closing(
                sqlite3.connect(f"file:{path}?mode=ro", uri=True, timeout=5)
            ) as db:
                files = db.execute(
                    "select digest from runs where digest is not null"
                ).fetchall()
            records = [fb.read(noise.parent / (name + ".json")) for (name,) in files]
            doc.update(
                noise=noise_results(v, records),
                windows=window_calibration.study(records, v["version"]),
                noise_key=key,
                noise_version=v["version"],
            )
    if doc != prior:
        write_json(REPORT, dict(doc, stamp=utc()))
    return 180
