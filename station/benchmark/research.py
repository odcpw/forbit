"""CPU-only Kepler comparison. Uses the development rows of the signed-off replay."""

import argparse
import hashlib
import io
import json
import platform
import sys
import tempfile
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version as installed
from pathlib import Path

import shifted
import transit_modes
from astropy.io import fits

KIT_SHA = "2de0078dbbc157dcbaa2cfcb313ad692eaa41806336b4fe15b569179dc96f081"
HOME = Path(__file__).resolve().parent
SOURCES = (
    "comb.py",
    "process_noise.py",
    "transit_modes.py",
    "shifted.py",
    "research.py",
)


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def sources():
    return {name: digest((HOME / name).read_bytes()) for name in SOURCES}


def init(kit):
    # Each process uses an isolated copy of the original CPU evaluation.
    # No CUDA modules, live station paths, network access or database writes.
    sys.path.insert(0, str(kit))
    import replay

    if replay.ROOT != kit:
        raise ValueError("Wrong replay directory")
    replay.verify()


def predict(curve, star, peaks, seed):
    import replay

    early = curve[4] <= 11
    result = transit_modes.search(curve[:, early], star, peaks)
    if not result["modes"]:
        return dict(**result, fit=None, control=dict(status="no candidate"))
    # Only one candidate goes to the original 50 ppm evaluation. No retry
    # with another peak if the later quarters veto this one.
    best = result["modes"][0]
    initial = replay.gpu.refine(curve, [best["period"]])
    fit = replay.score(curve, initial, initial["best"], replay.science)
    control = shifted.check(curve[:, ~early], best, seed)
    return dict(**result, fit=fit, control=control)


def evaluate(job):
    import replay

    row, cache = job
    if row["split"] != "development" or "excluded" in row:
        raise ValueError("Not a development case")
    data = replay.run.read(row, cache, offline=True)
    # Radius and gravity come from the first *early* public FITS header.
    first = min(row["files"], key=lambda v: v["quarter"])
    hdr = fits.getheader(cache / first["url"].split("/")[-1])
    star = transit_modes.host(hdr.get("RADIUS") or 0, hdr.get("LOGG") or 0)
    out = {}
    for index, (kind, curve, truth) in enumerate(replay.run.cases(row, data)):
        proposals = row["proposals"][kind]
        peaks = proposals["peaks"]
        result = predict(curve, star, peaks, 4 * int(row["kepid"]) + index)
        fit = result["fit"]
        result["passed"] = bool(fit and replay.passed(fit, kind, truth))
        if kind in ("CONFIRMED", "PLANET"):

            def close(periods, truth=truth):
                return any(abs(p / truth - 1) < 0.0005 for p in periods)

            result["coverage"] = dict(
                original=close(peaks),
                with_bls=close(peaks + [proposals["early_bls"]]),
                generated=close(result["raw"]),
                ranked=close([m["period"] for m in result["modes"]]),
                first=close([m["period"] for m in result["modes"][:1]]),
            )
            result["truth"] = truth
        out[kind] = result
    return dict(kepid=row["kepid"], host=star, cases=out)


def summarize(results, reference):
    groups = defaultdict(Counter)
    wrong = Counter()
    for doc in results:
        k = doc["kepid"]
        for name, v in doc["cases"].items():
            saved = reference[k][name]
            a, b = saved["passes"][0], v["passed"]
            g = groups[name]
            g["n"] += 1
            g["original"] += a
            g["trial"] += b
            g["gained"] += b and not a
            g["lost"] += a and not b
            check = v["control"]
            g["scored"] += check["status"] == "scored"
            g["above_all"] += check.get("exceed") == 0
            if "coverage" in v:
                # Proposal recall and final passes have different endpoints.
                # Keep even identically named baseline counts separate.
                for key, hit in v["coverage"].items():
                    g["proposal_" + key] += hit
            if name == "CONFIRMED" and not a:
                r = saved["fits"][0]["period"] / v["truth"]
                if min(abs(r / x - 1) for x in (1, 0.5, 2)) >= 0.01:
                    wrong["n"] += 1
                    wrong["passed"] += b
                    if not v["coverage"]["with_bls"]:
                        wrong["unavailable"] += 1
                        wrong["rescued"] += v["coverage"]["ranked"]
                        wrong["new_pass"] += b
    for counts in groups.values():
        if counts["trial"] - counts["original"] != counts["gained"] - counts[
            "lost"
        ] or any(v < 0 or v > counts["n"] for v in counts.values()):
            raise ValueError("Inconsistent paired denominators")
    return dict(
        hosts=len(results),
        groups=groups,
        wrong=wrong,
        fallback=sum(v["host"]["fallback"] for v in results),
    )


def checkpoint(job):
    row, cache, folder = job
    k = row["kepid"]
    path = folder / k
    if path.exists():
        doc = json.loads(path.read_bytes())
        data = doc["result"]
        if data["kepid"] != k or doc["digest"] != digest(
            json.dumps(data, sort_keys=True).encode()
        ):
            raise ValueError("Corrupt development checkpoint")
        return data
    data = evaluate((row, cache))
    stamp = digest(json.dumps(data, sort_keys=True, allow_nan=False).encode())
    with tempfile.NamedTemporaryFile("w", dir=folder, delete=False) as f:
        json.dump(dict(result=data, digest=stamp), f)
    Path(f.name).replace(path)
    return data


def run(archive, cache, out, workers, limit):
    raw = archive.read_bytes()
    if digest(raw) != KIT_SHA:
        raise ValueError("Expected the frozen Kepler replay ZIP")
    with tempfile.TemporaryDirectory() as path:
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            z.extractall(path)
        kit = Path(path) / "forbit-replay"
        rows = [
            r
            for r in json.loads((kit / "panel.json").read_bytes())
            if r["split"] == "development" and "excluded" not in r
        ]
        if len(rows) != 792 or len({r["kepid"] for r in rows}) != len(rows):
            raise ValueError("Incomplete development roster")
        version = sources()
        runtime = {
            k: installed(k) for k in ("numpy", "scipy", "batman-package", "astropy")
        }
        runtime.update(python=platform.python_version())
        identity = digest(
            json.dumps([KIT_SHA, version, runtime], sort_keys=True).encode()
        )
        folder = out.parent / (out.name + ".checkpoints") / identity
        folder.mkdir(parents=True, exist_ok=True)
        with ProcessPoolExecutor(workers, initializer=init, initargs=(kit,)) as pool:
            results = []
            for item in pool.map(
                checkpoint, [(r, cache, folder) for r in rows[:limit]]
            ):
                results.append(item)
                if len(results) % 50 == 0:
                    print(len(results), "hosts", flush=True)
        if version != sources():
            raise ValueError("Source changed during comparison")
        summary = summarize(results, json.loads((kit / "reference.json").read_bytes()))
        report = dict(
            kit=KIT_SHA,
            sources=version,
            runtime=runtime,
            identity=identity,
            complete=len(rows) == len(results),
            split="development",
            summary=summary,
            results=results,
        )
        with out.open("x") as f:
            json.dump(report, f, sort_keys=True, separators=(",", ":"), allow_nan=False)
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kit", type=Path, required=True)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--limit", type=int)
    args = p.parse_args()
    run(args.kit, args.cache, args.out, args.workers, args.limit)
