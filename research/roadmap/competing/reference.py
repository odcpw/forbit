"""Independent DR3 periods and historical planet checks. Keep the key off the scorer."""

import argparse
import csv
import gzip
import io
import math
import secrets
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "joint17"))
from enroll import LIMIT, key, observed, read, sha, sphere, write
from inject import FIELDS

NSS = "df1b93069a88b36ae45d299f351eaf7b30edc00b9f959a7023e29214144b36ce"
CAT = "2e6d5a87cb90f941bdc207aef93d61847df228ae7d56ffd38d3ab9255dd30fcf"
CAPS = {"gaia": 10, "rv": 14, "ttv": 24}
FILES = ("p.csv", "k.csv", "sources.txt", "nss.csv.gz")
CHORD = 2 * math.sin(math.radians(60 / 3600) / 2)


def matches(record, periods):
    tol = (
        max(0.0002, 3 * record["error"] / record["period"])
        if record["group"] == "gaia"
        else 0.0002
    )
    return [bool(abs(x / record["period"] - 1) <= tol) for x in periods]


def catalog(path):
    if sha(path) != CAT:
        raise ValueError("source catalogue")
    with fits.open(path) as f:
        for k, designation in zip(
            f[1].data["kic"], f[1].data["gaia_designation"], strict=True
        ):
            if k > 0 and designation:
                print(k, designation)


def ids(path):
    with path.open() as f:
        pairs = [
            (a, d) for a, b, c, d in map(str.split, f) if b == "Gaia" and c == "DR3"
        ]
    hosts = Counter(k for k, g in pairs)
    sources = Counter(g for k, g in pairs)
    return {g: k for k, g in pairs if hosts[k] == sources[g] == 1}


def spectra(path, kic):
    if sha(path) != NSS:
        raise ValueError("spectroscopic catalogue")
    candidates = {}
    count = Counter()
    with gzip.open(path, "rt") as f:
        rows = csv.reader(line for line in f if not line.startswith("#"))
        header = next(rows)
        idx = header.index("source_id")
        for row in rows:
            g = row[idx]
            if g not in kic:
                continue
            count[g] += 1
            s = dict(zip(header, row, strict=True))
            if s["nss_solution_type"] != "SB1" or s["flags"] != "0":
                continue
            p = float(s["period"])
            e = float(s["period_error"])
            if (
                60 <= p <= 300
                and 0 < e <= 0.005 * p
                and s["bit_index"] == "127"
                and s["phot_g_n_good_obs"] == s["phot_g_n_obs"] == "null"
                and int(s["rv_n_good_obs_primary"]) >= 15
                and float(s["significance"]) >= 20
                and float(s["efficiency"]) >= 0.2
                and abs(float(s["goodness_of_fit"])) <= 3
                and float(s["conf_spectro_period"]) >= 0.999
            ):
                candidates[g] = {
                    "group": "gaia",
                    "kic": kic[g],
                    "period": p,
                    "error": e,
                    "source": g,
                }
    return [r for g, r in candidates.items() if count[g] == 1]


def planets(work, hosts, positions):
    groups = defaultdict(list)
    with (work / "p.csv").open() as f:
        for p in csv.DictReader(f):
            if p["default_flag"] == "1":
                groups[p["pl_name"]].append(p)
    with (work / "k.csv").open() as f:
        for r in csv.DictReader(f):
            k, name = r["kepid"], r["kepler_name"]
            if (
                k not in hosts
                or k not in positions
                or r["koi_disposition"] != "CONFIRMED"
                or len(groups[name]) != 1
            ):
                continue
            p = groups[name][0]
            period = float(r["koi_period"])
            error = float(r["koi_period_err1"] or 0)
            group = (
                "rv" if p["rv_flag"] == "1" else "ttv" if p["ttv_flag"] == "1" else ""
            )
            if not (
                group
                and 60 <= period <= 300
                and 0 < error <= period * 0.0002
                and abs(float(p["pl_orbper"]) / period - 1) <= 0.0002
            ):
                continue
            xyz = sphere([[float(q["ra"]), float(q["dec"])] for q in (p, r)])
            if np.max(np.linalg.norm(xyz - positions[k], axis=1)) <= 2 * math.sin(
                math.radians(1 / 3600) / 2
            ):
                yield {
                    "group": group,
                    "kic": k,
                    "period": period,
                    "error": error,
                    "name": name,
                }


def inputs(work):
    locked = read(HERE / "enrollment.json")["inputs"]
    for name in ("snapshot.json", "selection.json", "exclude.json", "fields.json"):
        if sha(work.parent / name) != locked[name]:
            raise ValueError("cohort changed")
    return {name: sha(work / name) for name in FILES}


def choose(work, seed):
    stations = read(work.parent / "snapshot.json")
    used = set(read(work.parent / "selection.json")) | set(
        read(work.parent / "exclude.json")
    )
    prior = read(work.parent / "fields.json") + [
        s[1:3] for s in stations if s[0] in used
    ]
    fresh = cKDTree(sphere(prior + [s[1:3] for s in stations if s[4]]))
    old = cKDTree(sphere(prior))
    positions = dict(
        zip([s[0] for s in stations], sphere([s[1:3] for s in stations]), strict=True)
    )
    kic = ids(work / "sources.txt")
    groups = defaultdict(list)
    for item in spectra(work / "nss.csv.gz", kic):
        groups["gaia"].append(item)
    for item in planets(work, set(kic.values()), positions):
        groups[item["group"]].append(item)
    chosen = {}
    taken = []
    for group, limit in CAPS.items():
        count = 0
        index = fresh if group == "gaia" else old
        for item in sorted(
            groups[group], key=lambda x: key(seed, "select/" + x.get("name", x["kic"]))
        ):
            k = item["kic"]
            if k not in positions or index.query(positions[k])[0] <= CHORD:
                continue
            if any(np.linalg.norm(positions[k] - p) <= CHORD for p in taken):
                continue
            chosen[key(seed, "reference/" + k)] = item
            taken.append(positions[k])
            count += 1
            if count == limit:
                break
    return chosen


def commitment(work):
    return {
        "catalogues": inputs(work),
        "source": sha(Path(__file__)),
        "enrollment": sha(HERE / "enrollment.json"),
        "seed": sha(work / "seed"),
        "key": sha(work / "key.json"),
        "counts": dict(
            Counter(row["group"] for row in read(work / "key.json").values())
        ),
    }


def freeze(work):
    if (work / "packet").exists() or (work / "cache").exists():
        raise ValueError("already acquired")
    inputs(work)
    seed = secrets.token_bytes(32)
    chosen = choose(work, seed)
    with (work / "seed").open("xb") as f:
        f.write(seed)
    write(work / "key.json", chosen)
    write(work / "commitment.json", commitment(work))
    print(commitment(work)["counts"])


def fetch(work, k):
    path = work / "cache" / (k + ".fits")
    z = f"{int(k):09d}"
    req = Request(
        f"https://archive.stsci.edu/hlsps/kbonus-bkg/lcs/{z[:4]}/{z}/hlsp_kbonus-bkg_kepler_kepler_kic-{z}_kepler_v1.0_lc.fits",
        headers={
            "Range": f"bytes=0-{LIMIT - 1}",
            "User-Agent": "fOrbit/reference-research",
        },
    )
    for attempt in range(3):
        try:
            if path.is_file():
                return path, observed(path, k) is not None
            with urlopen(req, timeout=90) as f:
                if f.status == 206 and not f.headers.get(
                    "Content-Range", ""
                ).startswith("bytes 0-"):
                    raise ValueError("bad range")
                data = f.read(LIMIT)
            candidate = path.with_suffix(".part")
            candidate.write_bytes(data)
            ok = observed(candidate, k) is not None
            candidate.replace(path)
            return path, ok
        except (OSError, ValueError, KeyError, IndexError) as e:
            if attempt < 2:
                delay = 30 if isinstance(e, HTTPError) and e.code in (429, 503) else 3
                time.sleep(delay * (attempt + 1))
    return None, False


def package(path, out):
    with fits.open(io.BytesIO(path.read_bytes()), memmap=False) as hd:
        data = hd[1].data
        good = (data["SAP_QUALITY"] == 0) & (data["FLATTEN_MASK"] == 0)
        t, y, e, sap, q = [np.array(data[name][good], dtype=float) for name in FIELDS]
    with out.open("xb") as f:
        np.savez(f, t=t, y=y, e=e, sap=sap, q=q.astype(np.int16))
    return sha(out)


def receipt(work):
    return {
        "commitment": sha(work / "commitment.json"),
        "inputs": sha(work / "acquisition.json"),
        "tasks": sha(work / "packet/tasks.json"),
        "key": sha(work / "key.json"),
        "available": sum(bool(v) for v in read(work / "packet/tasks.json").values()),
        "counts": commitment(work)["counts"],
    }


def check(work):
    if commitment(work) != read(work / "commitment.json"):
        raise ValueError("reference enrollment changed")


def acquire(work):
    check(work)
    packet = work / "packet"
    (work / "cache").mkdir(exist_ok=True)
    packet.mkdir()
    tasks = {}
    archives = {}
    for token, r in sorted(read(work / "key.json").items()):
        path, ok = fetch(work, r["kic"])
        archives[token] = sha(path) if path else None
        tasks[token] = package(path, packet / (token + ".npz")) if ok else None
        print("Retrieved", len(tasks), flush=True)
    write(work / "acquisition.json", archives)
    write(packet / "tasks.json", tasks)
    write(work / "receipt.json", receipt(work))


def verify(work):
    check(work)
    if receipt(work) != read(work / "receipt.json"):
        raise ValueError("reference packet changed")
    tasks = read(work / "packet/tasks.json")
    archives = read(work / "acquisition.json")
    selected = read(work / "key.json")
    if selected.keys() != tasks.keys() or tasks.keys() != archives.keys():
        raise ValueError("reference membership")
    for token, r in selected.items():
        if (
            archives[token]
            and sha(work / "cache" / (r["kic"] + ".fits")) != archives[token]
        ):
            raise ValueError("reference photometry changed")
        if tasks[token] and sha(work / "packet" / (token + ".npz")) != tasks[token]:
            raise ValueError("input changed")
    print(receipt(work))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["catalog", "freeze", "acquire", "verify"])
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    globals()[args.action](args.path.resolve())
