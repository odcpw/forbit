"""Build a read-only results package, checking both rosters and the seed commitment."""

import argparse
import io
import json
import tempfile
import zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import double_transit
import numpy as np
from astropy.io import fits

import research
from research import HOME, digest

# Recorded before unsealing in commit 248ae23.
LOCK = "cdd26b9bf97991b06db927acdcb6de8c5663fd1d23f5e1d77426dca13e7ae02e"


def verify(root):
    def read(name):
        return json.loads((root / name).read_bytes())

    def check(name, expected):
        if digest((root / name).read_bytes()) != expected:
            raise ValueError("Changed " + name)

    check("forbit-replay.zip", research.KIT_SHA)
    check("lock.json", LOCK)
    lock = read("lock.json")
    check("plan.json", lock["plan"])
    check("double_transit.py", lock["exercise"])
    plan = read("plan.json")
    report = read("comparison.json")
    challenge = read("result.json")
    if not (
        report["complete"]
        and report["split"] == "development"
        and report["kit"] == research.KIT_SHA
        and report["sources"] == research.sources()
        and lock["kit"] == report["kit"]
    ):
        raise ValueError("Mismatched development run")
    for name, sha in lock["sources"].items():
        check("frozen/" + name if name == "research.py" else name, sha)
    if (
        challenge["lock"] != LOCK
        or digest(bytes.fromhex(challenge["seed"])) != lock["commitment"]
    ):
        raise ValueError("Broken injection commitment")
    with zipfile.ZipFile(root / "forbit-replay.zip") as z:
        panel = json.loads(z.read("forbit-replay/panel.json"))
        ref = json.loads(z.read("forbit-replay/reference.json"))
    roster = {
        r["kepid"]: r
        for r in panel
        if r["split"] == "development" and "excluded" not in r
    }
    dev = list(roster)
    if (
        dev != [r["kepid"] for r in report["results"]]
        or plan["ids"] != [r["kepid"] for r in challenge["rows"]]
        or set(plan["ids"]) & {r["kepid"] for r in panel}
        or plan["exposure_now"]
    ):
        raise ValueError("Wrong roster or reused stars")
    for row in report["results"]:
        if set(row["cases"]) != set(ref[row["kepid"]]):
            raise ValueError("Partial cases")
        for name, case in row["cases"].items():
            fit = case["fit"]
            if name in ("CONFIRMED", "PLANET"):
                meta = roster[row["kepid"]]
                if name == "CONFIRMED" and case["truth"] != meta["koi_period"]:
                    raise ValueError("Changed catalogue period")
                proposals = meta["proposals"][name]
                peaks = proposals["peaks"]
                ranked = [v["period"] for v in case["modes"]]
                candidates = dict(
                    original=peaks,
                    with_bls=peaks + [proposals["early_bls"]],
                    generated=case["raw"],
                    ranked=ranked,
                    first=ranked[:1],
                )
                if case["coverage"] != {
                    label: any(abs(p / case["truth"] - 1) < 0.0005 for p in periods)
                    for label, periods in candidates.items()
                }:
                    raise ValueError("Inconsistent proposal coverage")
            hit = bool(
                fit
                and not fit["flags"]
                and (
                    name not in ("PLANET", "CONFIRMED")
                    or abs(fit["period"] / case["truth"] - 1) < 0.0002
                )
            )
            if hit != case["passed"] or len(case["modes"]) > 6:
                raise ValueError("Changed detection result")
    summary = research.summarize(report["results"], ref)
    diagnostic = double_transit.summarize(challenge["rows"])
    if summary != report["summary"] or diagnostic != challenge["summary"]:
        raise ValueError("Inconsistent counts")
    return dict(
        development=summary,
        diagnostic=diagnostic,
        design=plan["design"],
        stamp=plan["stamp"],
        kit=report["kit"],
        lock=LOCK,
    )


def build(root):
    names = (
        *research.SOURCES,
        "method_report.py",
        "double_transit.py",
        "requirements.txt",
        "LICENSE",
        "METHODS.md",
    )
    for name in names:
        (root / name).write_bytes((HOME / name).read_bytes())
    summary = verify(root)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        for file in (
            *names,
            "frozen/research.py",
            "lock.json",
            "plan.json",
            "result.json",
            "comparison.json",
            "forbit-replay.zip",
        ):
            name = "forbit-methods/" + file
            z.writestr(
                zipfile.ZipInfo(name),
                (root / file).read_bytes(),
                compress_type=zipfile.ZIP_DEFLATED,
            )
    blob = buf.getvalue()
    summary["sha256"] = digest(blob)
    root.with_suffix(".zip").write_bytes(blob)
    root.with_suffix(".json").write_text(
        json.dumps(summary, sort_keys=True, allow_nan=False)
    )
    return summary


def repeat(job):
    """Reconstruct a released injection from the published seed and exact files."""
    import replay

    row, cache, offline, seed = job
    data = replay.run.read(row, cache, offline)
    hdr = fits.getheader(cache / row["files"][0]["url"].split("/")[-1])
    star = double_transit.host(hdr.get("RADIUS") or 0, hdr.get("LOGG") or 0)
    rng = np.random.default_rng(int(digest(seed + row["kepid"].encode()), 16))
    density = np.exp(rng.uniform(np.log(0.4), np.log(2.0)))
    p = rng.uniform(1.35, 3.5)
    q = rng.uniform(1.45 * p, 6.8)
    one = double_transit.inject(data, rng, p, rng.uniform(0.03, 0.06), density)
    two = double_transit.inject(one, rng, q, rng.uniform(0.012, 0.03), density)
    if (
        [p, q] != row["truth"]
        or double_transit.reference(two[:, two[4] <= 11]) != row["baseline"]
        or research.predict(two, star, (), 1729) != row["search"]
        or research.predict(data, star, (), 1729) != row["original"]
    ):
        raise ValueError("Challenge did not reproduce on " + row["kepid"])
    return row["kepid"]


def reproduce(cache, offline, workers):
    cache.mkdir(parents=True, exist_ok=True)
    doc = json.loads((HOME / "result.json").read_bytes())
    seed = bytes.fromhex(doc["seed"])
    with tempfile.TemporaryDirectory() as tmp:
        with zipfile.ZipFile(HOME / "forbit-replay.zip") as z:
            z.extractall(tmp)
        with ProcessPoolExecutor(
            workers, initializer=research.init, initargs=(Path(tmp) / "forbit-replay",)
        ) as pool:
            ids = list(
                pool.map(
                    repeat,
                    [
                        (r, cache, offline, seed)
                        for r in doc["rows"]
                        if "excluded" not in r
                    ],
                )
            )
    print("Exact challenge replays", len(ids))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path)
    parser.add_argument("--challenge", type=Path, metavar="CACHE")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    print(json.dumps(build(args.build) if args.build else verify(HOME), indent=2))
    if args.challenge:
        reproduce(args.challenge, args.offline, args.workers)
