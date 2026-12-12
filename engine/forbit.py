"""fOrbit science worker. Verification always reads pinned files, never the network."""

import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import sys
import zipfile
from pathlib import Path

import astropy
import motion
import numpy
import scipy
import transit
from archive import KOI, MSTARS, RAW, ROOT, RUNS, TCE, get, kbonus, sha, utc, write_json
from astropy.io import fits

HERE = Path(__file__).resolve().parent
SOURCES = [
    HERE / name
    for name in (
        "archive.py",
        "transit.py",
        "motion.py",
        "forbit.py",
        "requirements.txt",
    )
]
CONTROL = [11446443, 5689121, 6691030]


def source():
    return {p.name: sha(p) for p in SOURCES}


def versions():
    return {
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "scipy": scipy.__version__,
        "astropy": astropy.__version__,
    }


def identity(data):
    return hashlib.sha256(
        json.dumps(data, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def read(path):
    doc = json.loads(path.read_text())
    if identity(doc) != path.stem:
        raise ValueError(f"Report hash mismatch for {path.name}")
    return doc


def resolve(key):
    if not re.fullmatch("[a-f0-9]{6,64}", key):
        raise ValueError("Use at least 6 characters of a run ID")
    paths = list(RUNS.glob(key + "*.json"))
    if len(paths) != 1:
        raise ValueError(f"Expected one run matching {key}, found {len(paths)}")
    return paths[0]


def files(inputs):
    paths = {}
    for label, item in inputs.items():
        key = item["sha256"]
        if not re.fullmatch("[a-f0-9]{64}", key):
            raise ValueError("Invalid digest")
        path = RAW / key
        if not path.is_file() or sha(path) != key:
            raise ValueError(f"Missing or damaged {label} input {key}")
        paths[label] = path
    return paths


def compute(params, paths):
    return (transit if "kic" in params else motion).analyze(paths, params)


def save(params, inputs):
    result = compute(params, files(inputs))
    report = {
        "created": utc(),
        "inputs": inputs,
        "source": source(),
        "versions": versions(),
        "params": params,
        "result": result,
    }
    snapshot = ROOT / "engines" / identity(report["source"])
    snapshot.mkdir(exist_ok=True, parents=True)
    for path in SOURCES:
        dest = snapshot / path.name
        if not dest.exists():
            shutil.copyfile(path, dest)
        if sha(dest) != report["source"][path.name]:
            raise ValueError("Source changed during search")
    key = identity(report)
    write_json(RUNS / (key + ".json"), report)
    print(summary(key, result), flush=True)
    return result


def summary(key, res):
    info = ""
    if "period" in res:
        info = f"{res['period']:.6f} d   later S/N {res['holdout']['snr']}   {res['holdout']['n']} windows"
    if "tracks" in res:
        info = f"{len(res['tracks'])} tracks   {res['unmatched']} unmatched"
    return f"{key[:12]}  {res['title']:<16} {res['status']:<19} {info}"


def replay(path, export=False):
    doc = read(path)
    if doc["source"] != source() or doc["versions"] != versions():
        raise ValueError(
            "Engine or dependencies changed. Use the original evidence bundle or rerun the search."
        )
    paths = files(doc["inputs"])
    result = compute(doc["params"], paths)
    if identity(result) != identity(doc["result"]):
        raise ValueError("Reanalysis does not match saved report")
    print("Reproduced", summary(path.stem, result), flush=True)
    if export:
        dst = ROOT / "exports"
        dst.mkdir(exist_ok=True)
        dest = dst / (path.stem[:12] + ".zip")
        tmp = dest.with_suffix(f".{os.getpid()}.tmp")
        with zipfile.ZipFile(
            tmp, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=2
        ) as z:
            z.write(path, "runs/" + path.name)
            for p in set(paths.values()):
                z.write(p, "raw/" + p.name)
            for p in SOURCES:
                z.write(p, p.name)
            z.writestr(
                "README.txt",
                f"""fOrbit research record   {path.stem}
After inspecting the code, unpack here and use Python {platform.python_version()}.
uv venv --python {platform.python_version()}
uv pip sync requirements.txt
FORBIT_HOME="$PWD" OPENBLAS_NUM_THREADS=1 .venv/bin/python forbit.py verify {path.stem[:12]}

The JSON contains full URLs, SHA-256 digests, per-event data or measured sky positions,
environment versions, and the screening decision. The raw files use SHA-256 filenames.
Hashes detect changes. They do not establish authorship or scientific priority.
A replay checks arithmetic on identical data. No output establishes a discovery.
Kepler data credit Martinez-Palomera et al., KBONUS-BKG, DOI 10.17909/7jbr-w430,
CC BY 4.0. Derived detrending, folds and screening by fOrbit. Catalogues from
NASA Exoplanet Archive. ZTF images via IPAC/IRSA. Ephemerides via NASA/JPL SB Identification.
Review the data providers' publication and acknowledgment policies before sharing.
""",
            )
        tmp.replace(dest)
        print("Saved", dest, flush=True)


def records():
    for path in sorted(
        RUNS.glob("*.json"), key=lambda p: p.stat().st_mtime_ns, reverse=True
    ):
        yield path.stem, read(path)


def batch(targets, mode, refresh, stars=None):
    shared = {"koi": get(KOI, "csv", refresh), "tce": get(TCE, "csv", refresh)}
    if stars:
        shared["selection"] = stars
    failed = []
    for i, kic in enumerate(targets):
        try:
            if kic <= 0 or kic > 999999999:
                raise ValueError("Invalid KIC")
            print(
                f"{i + 1}/{len(targets)}  KIC {kic}   fetching light curve", flush=True
            )
            inputs = dict(shared, curve=get(kbonus(kic), refresh=refresh))
            print(
                f"{i + 1}/{len(targets)}  KIC {kic}   searching 0.7 to 25 days",
                flush=True,
            )
            res = save({"kic": kic, "mode": mode}, inputs)
            if mode == "injected" and abs(res.get("period", 0) - 3.617) > 0.002:
                raise ValueError("Injected period not recovered")
            if mode == "inverted" and not res["flags"]:
                raise ValueError("Unexpected inverted signal passed vetting")
            if kic in CONTROL and mode == "observed":
                expected = {11446443: 2.470613377, 5689121: 13.77, 6691030: 4.772}[kic]
                if (
                    abs(res.get("period", 0) - expected) > 0.002
                    or res["score"] < 5
                    or res["flags"]
                ):
                    raise ValueError("Control period or later signal missed")
        except (
            OSError,
            ValueError,
            KeyError,
            RuntimeError,
            ArithmeticError,
            IndexError,
        ) as exc:
            failed.append(kic)
            print(f"KIC {kic} failed · {exc}", file=sys.stderr, flush=True)
    if failed:
        raise ValueError(f"Failed KICs: {failed}. Completed reports are saved.")


def field(p, refresh, hunt=False):
    if not (0 <= p["ra"] < 360 and -75 <= p["dec"] <= 75 and 0.05 <= p["size"] <= 0.6):
        raise ValueError("Use RA 0..<360, Dec -75..75 and width 0.05..0.6 degrees")
    print("Reading ZTF exposure list", flush=True)
    meta = get(motion.query(p, 60 if hunt else 1), "csv", refresh)
    if hunt:
        used = {
            doc["params"]["date"]
            for _, doc in records()
            if doc["result"]["kind"] == "Motion"
            and abs(doc["params"]["ra"] - p["ra"]) < 0.1
            and abs(doc["params"]["dec"] - p["dec"]) < 0.1
        }
        choices = [
            date for date in motion.nights(RAW / meta["sha256"]) if date not in used
        ]
        if not choices:
            raise ValueError(
                "No more well-spaced nights. Choose a new field or start date."
            )
        p = dict(p, start=p["date"], date=choices[0])
        print(f"Searching {p['date']} at {p['ra']}, {p['dec']}", flush=True)
    elif p["date"] not in motion.nights(RAW / meta["sha256"]):
        raise ValueError(
            "Too few well-spaced observations. Use hunt to select a night."
        )
    inputs = {"metadata": meta}
    urls = list(motion.images(RAW / meta["sha256"], p))
    for i, url in enumerate(urls):
        print(f"ZTF image {i + 1}/{len(urls)}", flush=True)
        inputs[f"image{i}"] = get(url, refresh=refresh)
    header = fits.getheader(RAW / inputs[f"image{(len(urls) - 1) // 2}"]["sha256"])
    print("Checking JPL ephemerides for Palomar", flush=True)
    inputs["jpl"] = get(motion.jpl(p, motion.midtime(header)), "json", refresh)
    print("Linking detections across frames", flush=True)
    return save(p, inputs)


def main():
    cli = argparse.ArgumentParser(
        prog="forbit", description="No arguments opens the FrankenTUI workbench."
    )
    sub = cli.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list", help="show run IDs and results")
    for command, helptext in [
        ("verify", "rehash inputs and rerun offline"),
        ("export", "verify and package raw inputs, code and report"),
        ("show", "read the full JSON report"),
    ]:
        sub.add_parser(command, help=helptext).add_argument("id")
    for command, helptext in [
        ("scan", "search individual KIC numbers"),
        ("next", "search unseen KICs in the KBonus M-star catalog"),
        ("hunt", "pick an unsearched ZTF night in a 60-day interval"),
        ("field", "link ZTF sources for a UTC date, RA and Dec in degrees"),
        ("benchmark", "recover three documented periods and five known asteroids"),
        ("controls", "inject a 3.617-day dip and invert a real curve"),
    ]:
        parser = sub.add_parser(command, help=helptext)
        parser.add_argument(
            "--refresh",
            action="store_true",
            help="fetch fresh snapshots instead of using cached files",
        )
        if command == "scan":
            parser.add_argument("kic", type=int, nargs="+")
        if command == "next":
            parser.add_argument("count", type=int, nargs="?", default=5)
            parser.add_argument("--offset", type=int, default=0)
        if command == "hunt":
            parser.add_argument("--start", default="2021-01-26")
            parser.add_argument("--ra", type=float, default=170.34)
            parser.add_argument("--dec", type=float, default=5.07)
            parser.add_argument("--size", type=float, default=0.36)
        if command == "field":
            parser.add_argument("date")
            parser.add_argument("ra", type=float)
            parser.add_argument("dec", type=float)
            parser.add_argument("--size", type=float, default=0.44)
    args = cli.parse_args()
    if args.cmd == "list":
        for key, doc in records():
            print(summary(key, doc["result"]))
    elif args.cmd == "show":
        print(json.dumps(read(resolve(args.id)), indent=2))
    elif args.cmd in ("export", "verify"):
        replay(resolve(args.id), args.cmd == "export")
    elif args.cmd == "benchmark":
        batch(CONTROL, "observed", args.refresh)
        r = field(motion.DEMO, args.refresh)
        if sum(bool(t["matches"]) for t in r["tracks"]) < 5:
            raise ValueError("Fewer than five catalogued tracks recovered")
    elif args.cmd == "controls":
        for mode in ("injected", "inverted"):
            batch([6099813], mode, args.refresh)
    elif args.cmd == "hunt":
        field(
            {"ra": args.ra, "dec": args.dec, "date": args.start, "size": args.size},
            args.refresh,
            True,
        )
    elif args.cmd == "field":
        field(
            {"ra": args.ra, "dec": args.dec, "date": args.date, "size": args.size},
            args.refresh,
        )
    elif args.cmd == "scan":
        batch(args.kic, "observed", args.refresh)
    else:
        if not 1 <= args.count <= 1000 or args.offset < 0:
            raise ValueError("Use 1–1000 stars and a nonnegative offset")
        done = {
            doc["params"].get("kic")
            for _, doc in records()
            if doc["params"].get("mode") == "observed"
        }
        stars = get(MSTARS, refresh=args.refresh)
        ids = fits.getdata(RAW / stars["sha256"], 1)["kic"][args.offset :]
        targets = list(
            dict.fromkeys(
                int(k) for k in ids if k > 0 and k not in done and k not in CONTROL
            )
        )[: args.count]
        if not targets:
            raise ValueError("No unseen M-star KICs from this offset")
        batch(targets, "observed", args.refresh, stars)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit("Stopped. Finished reports are intact.")
    except (
        OSError,
        ValueError,
        KeyError,
        RuntimeError,
        ArithmeticError,
        IndexError,
    ) as exc:
        sys.exit(f"fOrbit · {exc}")
