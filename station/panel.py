"""Frozen public Kepler evaluation panel. No writes to survey or review tables."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import fcntl
import json
from pathlib import Path
import shutil
import sqlite3
import io
import time
import traceback
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import numpy as np
from astropy.io import fits

from common import (DATA, DB, HERE, RAW, ROOT, archive_budget, atomic_write,
                    fb, sha, utc, write_json)
import investigate
from benchmark import run
import survey

ROOT_DIR = DATA / "panel"
CACHE = ROOT_DIR / "lightcurves"
DATES = ("2011177032512", "2011271113734", "2012004120508",
         "2012088054726", "2012179063303", "2012277125453")
COUNTS = {"CONFIRMED": 300, "FALSE POSITIVE": 300, "EB": 200, "COMPARISON": 200}
# The previous coordinator used exactly the same selection, inputs and scoring.
# Validate its content hashes against the same inputs. Retire when scoring changes.
PREVIOUS_PANEL = "ea9aaff3f7cc8c0b4afa8274f0c77369ffc93fc2bf390a6261f97964ba96a650"


class CoverageError(ValueError):
    """Fixed input fails the frozen protocol before either detector runs."""


class MissingQuarters(CoverageError):
    """Confirm the same set of 404s on a later pass before excluding the host."""


def rank(k):
    return fb.identity(["panel-v1", str(k)])


def select(c):
    """Select by catalogue properties only, before running either detector."""
    snapshot = json.loads(c.execute("select doc from surveys order by rowid desc limit 1").fetchone()[0])
    inputs = {k: snapshot["inputs"][k] for k in ("koi", "eb")}
    for item in inputs.values():
        if sha(RAW / item["sha256"]) != item["sha256"]:
            raise ValueError("Catalogue digest mismatch")
    pilot = HERE / "benchmark/controls.json"
    exclude = {d["kepid"] for d in json.loads(pilot.read_text())["controls"]}
    stars = {k: (mag, q, crowd, psf) for k,mag,q,crowd,psf in c.execute(
        """select kic,mag,quarters,crowd,psf from stars where quarters>=12 and mag>0
           and crowd is not null and psf is not null""") if k not in exclude}
    labels = defaultdict(list)
    for r in survey.rows(inputs, "koi"):
        labels[r["kepid"]].append(r)
    binaries = {str(int(r["KIC"])): float(r["Per"]) for r in survey.rows(inputs, "eb")}
    pools = defaultdict(list)
    for k in sorted(stars, key=rank):
        items = labels.get(k, [])
        if k in binaries and all(x["koi_disposition"] == "FALSE POSITIVE" for x in items):
            label, period = "EB", binaries[k]
        elif k not in binaries and len(items) == 1:
            label, period = items[0]["koi_disposition"], float(items[0]["koi_period"] or 0)
        else:
            continue
        if label in COUNTS and 1.2 < period < 7 and len(pools[label]) < COUNTS[label]:
            pools[label].append(dict(kepid=k, koi_disposition=label, koi_period=period))
    # Nearest available comparison by magnitude, coverage, crowding and PSF.
    # An unmatched catalogue entry is not a known planet-free star.
    candidates = sorted(k for k, in c.execute(
        "select kic from coverage where dr='complete' and links='[]'")
        if k in stars and k not in labels and k not in binaries)
    values = np.array([stars[k] for k in candidates])
    used = np.zeros(len(candidates), dtype=bool)
    for ref in pools["CONFIRMED"][:COUNTS["COMPARISON"]]:
        delta = (values - stars[ref["kepid"]]) / [.5, 2, .1, .1]
        cost = np.sum(delta**2, axis=1)
        cost[used] = np.inf
        ix = int(np.argmin(cost))
        if used[ix]:
            raise ValueError("Insufficient comparison pool")
        used[ix] = True
        pools["COMPARISON"].append(dict(kepid=candidates[ix], koi_disposition="COMPARISON",
                                         koi_period=0., matched_to=ref["kepid"]))
    panel = []
    for name, count in COUNTS.items():
        if len(pools[name]) != count:
            raise ValueError(f"Insufficient {name} hosts")
        for i, entry in enumerate(pools[name]):
            # Paired comparison stars keep the same split as their matched host.
            k = entry["kepid"]
            panel.append(dict(entry, reserved=(i % 5 == 4), properties=stars[k]))
    if len({row["kepid"] for row in panel}) != sum(COUNTS.values()):
        raise ValueError("Overlapping benchmark hosts")
    return dict(inputs=inputs, pilot=sha(pilot), stars=snapshot["source"],
                survey=snapshot["code"], selector=sha(Path(__file__)),
                properties=["G", "quarters", "crowding", "psf"],
                controls=sorted(panel, key=lambda row: fb.identity(["order", row["kepid"]])))


def manifest(c):
    pinned = ROOT_DIR / "manifest"
    if not pinned.exists():
        doc = select(c)
        digest = fb.identity(doc)
        write_json(ROOT_DIR / (digest + ".json"), doc)
        atomic_write(pinned, digest.encode())
    return fb.read(ROOT_DIR / (pinned.read_text().strip() + ".json"))


def validate_quarter(raw, k, quarter):
    # Some Kepler DR25 products include CHECKSUM without DATASUM. In that
    # case Astropy 8 verify_checksum assumes zero data. Sum *all* original
    # 32-bit words including header and FITS padding, without reserialization.
    end = 0
    with fits.open(io.BytesIO(raw), memmap=False) as hdus:
        hdus.verify("exception")
        if (hdus[0].header["KEPLERID"] != int(k) or hdus[0].header["QUARTER"] != quarter
                or hdus[1].name != "LIGHTCURVE" or not len(hdus[1].data)):
            raise ValueError("Wrong quarter or target")
        for hdu in hdus:
            info = hdu.fileinfo()
            start = info["hdrLoc"]
            if end != start or "CHECKSUM" not in hdu.header:
                raise ValueError("Missing FITS checksum or discontinuous HDU")
            end = info["datLoc"] + info["datSpan"]
            if end > len(raw) or end % 2880:
                raise ValueError("Incomplete FITS HDU")
            total = int(np.frombuffer(raw, dtype=">u4", offset=start,
                                      count=(end-start)//4).sum(dtype=np.uint64))
            while total >> 32:
                total = (total & 0xffffffff) + (total >> 32)
            if total != 0xffffffff or hdu.verify_datasum() == 0:
                raise ValueError("Invalid whole-HDU FITS checksum")
    if end != len(raw):
        raise ValueError("Trailing FITS data")


def fetch(k, quarter):
    key = str(int(k)).zfill(9)
    name = f"kplr{key}-{DATES[quarter-9]}_llc.fits"
    url = f"https://archive.stsci.edu/missions/kepler/lightcurves/{key[:4]}/{key}/{name}"
    dest = CACHE / name
    if not dest.exists():
        # Give the survey first call on MAST and the rolling reserve.
        while reason := pause():
            print(reason, flush=True)
            time.sleep(30)
        with archive_budget(url, lab=True), urlopen(
            Request(url, headers={"User-Agent": "fOrbit/0.2 Kepler evaluation"}),
            timeout=90
        ) as response:
            raw = response.read(8 * 1024**2)
            if len(raw) >= 8 * 1024**2 or len(raw) != int(response.headers.get("Content-Length", len(raw))):
                raise ValueError("Invalid light curve length")
        validate_quarter(raw, k, quarter)
        atomic_write(dest, raw)
    else:
        validate_quarter(dest.read_bytes(), k, quarter)
    return dict(quarter=quarter, url=url, sha256=sha(dest))


def acquire(row):
    k = row["kepid"]
    pin = ROOT_DIR / (k + ".inputs")
    if pin.exists():
        doc = fb.read(ROOT_DIR / (pin.read_text().strip() + ".json"))
        if doc["kepid"] != k:
            raise ValueError("Mismatched cache key")
        return doc["files"]
    files = []
    for q in (9, 12):
        group = []
        missing = []
        for n in range(q, q+3):
            try:
                group.append(fetch(k, n))
            except HTTPError as exc:
                if exc.code != 404:
                    raise
                missing.append(n)
            if len(group) == 2:
                break
        if len(group) != 2:
            raise MissingQuarters("Missing quarters " + ", ".join(map(str, missing)))
        files.extend(group)
    doc = dict(kepid=k, files=files)
    digest = fb.identity(doc)
    write_json(ROOT_DIR / (digest + ".json"), doc)
    atomic_write(pin, digest.encode())
    return files


def load_curve(row, files):
    try:
        return run.read(dict(row, files=files), CACHE, offline=True)
    except ValueError as exc:
        # Only these pre-detector checks are exclusions. Integrity errors,
        # malformed files and detector failures must stay visible as failures.
        if str(exc) in ("Insufficient coverage or unordered data",
                        "Need two disjoint train and two test quarters"):
            raise CoverageError(str(exc)) from exc
        raise


def evaluate(folder, row, files, version):
    # A paired comparison uses the very same bytes and data transformations.
    a = load_curve(row, files)
    results = []
    for kind, data, truth in run.cases(row, a):
        for detector in (investigate.station_detector, run.baseline):
            key = dict(version=version, star=row, files=files, kind=kind,
                       detector=detector.__name__, seed=run.SEED)
            ptr = folder / fb.identity(key)
            if ptr.exists():
                saved = fb.read(folder / (ptr.read_text().strip()+".json"))
                if saved["key"] != key:
                    raise ValueError("Mismatched case")
            else:
                result = detector(data)
                hit = not result["flags"]
                positive = kind in ("CONFIRMED", "PLANET")
                if positive:
                    hit = hit and abs(result["period"]/truth-1) < run.TOLERANCE
                saved = dict(key=key, hit=bool(hit), expected_period=truth or None,
                             measurement=result)
                digest = fb.identity(saved)
                write_json(folder / (digest+".json"), saved)
                atomic_write(ptr, digest.encode())
            results.append((kind, detector.__name__, saved["hit"]))
    return results


def report(folder, version, panel, seen, completed, errors, excluded, reused, state, current=None):
    from scipy.stats import binomtest
    totals = defaultdict(Counter)
    for values in completed.values():
        for kind, detector, hit in values:
            totals[kind, detector][hit] += 1
    rates = []
    for (kind, detector), outcomes in sorted(totals.items()):
        hits, n = outcomes[True], sum(outcomes.values())
        ci = binomtest(hits, n).proportion_ci(method="wilson")
        rates.append(dict(kind=kind, detector=detector, hits=hits, n=n,
                          metric="recovered" if kind in ("CONFIRMED", "PLANET") else "passed",
                          interval95=list(ci)))
    doc = dict(stamp=utc(), version=version, manifest=fb.identity(panel),
               state=state, current=current, counts=COUNTS, reserved=sum(
                   row["reserved"] for row in panel["controls"]),
               completed=len(completed), overlap=seen, failures=len(errors), rates=rates,
               excluded=len(excluded), reused=reused,
               exclusion_reasons=Counter(e["reason"] for e in excluded.values()),
               excluded_by_class=Counter(e["star"]["koi_disposition"] for e in excluded.values()))
    write_json(folder / "status.json", dict(doc, errors=errors, exclusions=excluded))
    write_json(ROOT_DIR / "status.json", doc)


def pause():
    trial = DATA / "download-trial.json"
    if trial.exists() and json.loads(trial.read_text())["state"] in ("warming", "measuring"):
        return "Waiting for transfer trial"
    if shutil.disk_usage(ROOT).free < 120*2**30:
        return "Storage pause"
    prefetch = DATA / "prefetch.json"
    if prefetch.exists():
        buffer = json.loads(prefetch.read_text())
        if buffer["state"] == "Cooling down" or (buffer["state"] == "Downloading"
                and buffer["bytes"] < .90 * buffer["target"]):
            return "Waiting for survey reserve"



def checkpoint(folder, row, suffix):
    path = folder / (row["kepid"] + suffix)
    if not path.exists():
        return
    doc = fb.read(folder / (path.read_text().strip() + ".json"))
    if doc["version"] != folder.name or doc["star"] != row:
        raise ValueError("Stale checkpoint")
    return doc


def verify_previous(folder, row, doc):
    """Keep the original producing version, checking both detectors for each case."""
    k = row["kepid"]
    pin = (ROOT_DIR / (k + ".inputs")).read_text().strip()
    if fb.read(ROOT_DIR / (pin + ".json")) != dict(kepid=k, files=doc["files"]):
        raise ValueError("Changed panel inputs")
    outcomes = []
    for kind in (row["koi_disposition"], "BLOCK", "PLANET", "BINARY"):
        for detector in (investigate.station_detector, run.baseline):
            key = dict(version=folder.name, star=row, files=doc["files"], kind=kind,
                       detector=detector.__name__, seed=run.SEED)
            digest = (folder / fb.identity(key)).read_text().strip()
            result = fb.read(folder / (digest + ".json"))
            if result["key"] != key or type(result["hit"]) is not bool:
                raise ValueError("Mismatched panel result")
            outcomes.append([kind, detector.__name__, result["hit"]])
    if doc["results"] != outcomes:
        raise ValueError("Mismatched host outcomes")


def resume(folder, previous, queue):
    completed, excluded, errors = {}, {}, {}
    reused = Counter()
    status = folder / "status.json"
    if not status.exists():
        status = previous / "status.json"
    saved = json.loads(status.read_text()) if status.exists() else {}
    if saved and saved["version"] != status.parent.name:
        raise ValueError("Wrong panel status")
    for row in queue:
        k = row["kepid"]
        current = checkpoint(folder, row, ".done")
        if current:
            completed[k] = current["results"]
        elif doc := checkpoint(folder, row, ".excluded"):
            excluded[k] = doc
        elif doc := checkpoint(previous, row, ".done"):
            verify_previous(previous, row, doc)
            completed[k] = doc["results"]
            reused[previous.name] += 1
        elif error := saved.get("errors", {}).get(k):
            errors[k] = (dict(message=error, attempts=1, due=0)
                         if isinstance(error, str) else error)
            # Recheck legacy input failures offline, even if the archive is paused.
            if error == "Insufficient coverage or unordered data" and (ROOT_DIR / (k + ".inputs")).exists():
                files = None
                try:
                    files = acquire(row)
                    load_curve(row, files)
                except (ValueError, OSError) as exc:
                    record_failure(folder, row, errors, excluded, exc, files)
    return completed, excluded, errors, reused


def record_failure(folder, row, errors, excluded, exc, files=None):
    k = row["kepid"]
    prior = errors.get(k, {})
    message = str(exc)[:160]
    missing = isinstance(exc, MissingQuarters)
    if isinstance(exc, CoverageError) and (not missing or prior.get("missing") == message):
        doc = dict(version=folder.name, star=row, reason=message, files=files, stamp=utc())
        digest = fb.identity(doc)
        write_json(folder / (digest + ".json"), doc)
        atomic_write(folder / (k + ".excluded"), digest.encode())
        excluded[k] = doc
        errors.pop(k, None)
        print("Excluded", k, message, flush=True)
    else:
        attempts = prior.get("attempts", 0) + 1
        delay = min(21600, 300 * 2 ** min(7, attempts - 1))
        errors[k] = dict(message=message, attempts=attempts, due=time.time()+delay,
                         missing=message if missing else prior.get("missing"))
        print("Deferred", k, message, flush=True)


def main():
    ROOT_DIR.mkdir(exist_ok=True)
    CACHE.mkdir(exist_ok=True)
    lock = (ROOT_DIR / "worker.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    with sqlite3.connect(f"file:{DB}?mode=ro", uri=True) as c:
        panel = manifest(c)
        # Freeze overlap before scoring, rather than counting subsequent passes.
        overlap = ROOT_DIR / "overlap.json"
        if not overlap.exists():
            seen = set(k for k, in c.execute("select kic from screens"))
            write_json(overlap, dict(at=utc(), hosts=[v["kepid"] for v in panel["controls"]
                                                      if v["kepid"] in seen]))
    seen = len(json.loads(overlap.read_text())["hosts"])
    inputs = dict(engine=investigate.version("benchmark"), manifest=fb.identity(panel),
                  versions=fb.versions(),
                  fnp=sha(next((HERE.parent / "fnp/fnp_python").glob("*.so"))))
    version = fb.identity(dict(inputs, panel=sha(Path(__file__))))
    previous = ROOT_DIR / fb.identity(dict(inputs, panel=PREVIOUS_PANEL))
    folder = ROOT_DIR / version
    folder.mkdir(exist_ok=True)
    queue = [v for v in panel["controls"] if not v["reserved"]]
    completed, excluded, errors, reused = resume(folder, previous, queue)

    def status(state, k=None):
        report(folder, version, panel, seen, completed, errors, excluded, reused, state, k)

    # Run a single download ahead. One CPU baseline and one CUDA owner per host.
    with ThreadPoolExecutor(1) as fetcher:
        while len(completed) + len(excluded) < len(queue):
            now = time.time()
            pending = [v for v in queue if v["kepid"] not in completed
                       and v["kepid"] not in excluded
                       and errors.get(v["kepid"], {}).get("due", 0) <= now]
            if not pending:
                status("Waiting for retry")
                time.sleep(max(1, min(e["due"] for e in errors.values()) - now))
                continue
            upcoming = None
            for i, row in enumerate(pending):
                k = row["kepid"]
                while reason := pause():
                    status(reason)
                    time.sleep(30)
                status("Evaluating", k)
                try:
                    files = (upcoming or fetcher.submit(acquire, row)).result()
                    upcoming = None
                except Exception as exc:
                    upcoming = None
                    record_failure(folder, row, errors, excluded, exc)
                    status("Checking coverage" if isinstance(exc, CoverageError) else "Archive delay")
                    time.sleep(90 if getattr(exc, "code", None) in (429, 503) else 5)
                    continue
                if i+1 < len(pending):
                    upcoming = fetcher.submit(acquire, pending[i+1])
                try:
                    results = evaluate(folder, row, files, version)
                    doc = dict(version=version, star=row, files=files, results=results)
                    digest = fb.identity(doc)
                    write_json(folder / (digest + ".json"), doc)
                    atomic_write(folder / (k + ".done"), digest.encode())
                    completed[k] = results
                    errors.pop(k, None)
                    print("Evaluated", k, digest, flush=True)
                except CoverageError as exc:
                    record_failure(folder, row, errors, excluded, exc, files)
                except Exception as exc:
                    traceback.print_exc()
                    record_failure(folder, row, errors, excluded, exc, files)
        status("Evaluation complete")


if __name__ == "__main__":
    main()
