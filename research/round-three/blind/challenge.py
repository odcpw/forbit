"""Commit inputs, run unlabelled decisions and reveal labels in separate processes."""

from pathlib import Path
import secrets, json, sys, os, datetime, platform
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import scipy, astropy
from astropy.io import fits
from scipy.stats import beta
from acquire import HERE, CACHE, sha

OUT = Path(os.environ.get("RESULTS", HERE / "result"))
WORK = Path(os.environ.get("CHALLENGE_WORK", CACHE / "hidden"))


def require(v):
    if not v:
        raise ValueError("Evidence mismatch or incomplete run")


def read(p):
    return json.loads(p.read_bytes())


def digest(p):
    return sha(p.read_bytes())


def save(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, allow_nan=False, sort_keys=True, separators=(",", ":"))
        f.write("\n")


def versions():
    files = [
        HERE / x
        for x in (
            "acquire.py",
            "selection.json",
            "sources.json",
            "Protocol.md",
            "estimator.py",
            "population.py",
            "recurrence.py",
            "challenge.py",
        )
    ]
    return dict(
        code={p.name: digest(p) for p in files},
        runtime=[
            platform.python_version(),
            np.__version__,
            scipy.__version__,
            astropy.__version__,
        ],
    )


def seal_path(i):
    return OUT / ("seal-" + str(i) + ".json")


files = ["spec.json", "manifest.json", "decisions.json", "reveal.json"]


def seal(i, write=False):
    path = seal_path(i)
    v = dict(
        files={
            x: digest(OUT / x)
            for x in ([files[i]] if i != 3 else ["reveal.json", "summary.json"])
        },
        previous=digest(seal_path(i - 1)) if i else None,
    )
    if write:
        v["utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        save(path, v)
        print(i, digest(path), v["utc"], flush=True)
    else:
        old = read(path)
        old.pop("utc")
        require(v == old)


def lock():
    OUT.mkdir(exist_ok=True)
    save(OUT / files[0], versions())
    seal(0, True)


def commit():
    from population import extract, scenes
    import random

    WORK.mkdir(exist_ok=False, mode=0o700, parents=True)
    key = (
        read(HERE / "result/reveal.json")["seed"]
        if "--replay" in sys.argv
        else secrets.token_hex(32)
    )
    rng = random.Random(key)
    rows = read(HERE / "sources.json")
    require(len(rows) == 192 and len({x["file"].split("_")[3] for x in rows}) == 192)
    data = {}
    truth = {}
    enrolled = []
    vectors = []
    for j, row in enumerate(rows):
        ent = dict(index=j, field=row["field"])
        enrolled.append(ent)
        if "failed" in row:
            ent["excluded"] = "archive"
            continue
        f = CACHE / row["file"]
        require(digest(f) == row["sha256"])
        header = fits.getheader(f)
        ra, dec = np.radians([float(header.get(k, "nan")) for k in ("ALPHA", "DELTA")])
        if not np.isfinite(ra + dec):
            ent["excluded"] = "coordinates"
            continue
        vec = np.array(
            [np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)]
        )
        if any(v @ vec >= np.cos(np.radians(0.05)) for v in vectors):
            ent["excluded"] = "neighbour"
            continue
        x = extract(f)
        if x is None:
            ent["excluded"] = "coverage"
            continue
        vectors.append(vec)
        for kind, obs in scenes(rng.getrandbits(128), *x):
            tag = f"{rng.getrandbits(128):032x}"
            obsfile = WORK / (tag + ".npz")
            np.savez(obsfile, **obs)
            data[tag] = digest(obsfile)
            truth[tag] = [j, kind]
    save(WORK / "labels.json", dict(seed=key, truth=truth))
    save(
        OUT / files[1],
        dict(inputs=data, roster=enrolled, labels=digest(WORK / "labels.json")),
    )
    seal(1, True)


def blind(job):
    from estimator import measure

    k, h = job
    p = WORK / (k + ".npz")
    require(digest(p) == h)
    with np.load(p, allow_pickle=False) as obs:
        return k, measure(**obs)


def run():
    inputs = read(OUT / files[1])["inputs"]
    with ProcessPoolExecutor(4) as pool:
        d = dict(pool.map(blind, sorted(inputs.items()), chunksize=4))
    require(inputs.keys() == d.keys())
    save(OUT / files[2], d)
    seal(2, True)


def bound(n, k, upper):
    if not n:
        return None
    if upper:
        return float(beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0
    return float(beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0


def reduce(manifest, decisions, labels):
    from population import KINDS

    require(decisions.keys() == labels.keys() == manifest["inputs"].keys())
    hosts = {x["index"]: {} for x in manifest["roster"] if "excluded" not in x}
    arms = ("baseline", "nominal", "guarded")
    for tag, (i, kind) in labels.items():
        d = decisions[tag]
        row = {"baseline": d["baseline"], **{a: d[a]["passed"] for a in arms[1:]}}
        require(not any(row.values()) or row["baseline"])
        require(kind not in hosts[i])
        hosts[i][kind] = row
    require(all(set(c) == set(KINDS) for c in hosts.values()))

    def group(ids):
        def count(f):
            return sum(bool(f(hosts[j])) for j in ids)

        def ok(c, a):
            return c["natural_pair"][a] and not c["natural_single"][a]

        result = {"hosts": len(ids)}
        for a in arms:
            stats = {k: count(lambda c: c[k][a]) for k in KINDS}
            stats.update(
                reviews=sum(stats.values()),
                natural_distinct=count(lambda c: ok(c, a)),
                lost=count(lambda c: ok(c, "baseline") and not ok(c, a)),
                removed=count(
                    lambda c: c["gap_single"]["baseline"] and not c["gap_single"][a]
                ),
                gap_retained=count(
                    lambda c: c["gap_pair"]["baseline"] and c["gap_pair"][a]
                ),
                gap_distinct=count(
                    lambda c: c["gap_pair"][a] and not c["gap_single"][a]
                ),
            )
            result[a] = stats
        return result

    overall = group(list(hosts))
    fields = {
        k: group([i for i in hosts if manifest["roster"][i]["field"] == k])
        for k in sorted({x["field"] for x in manifest["roster"]})
    }
    b, g = overall["baseline"], overall["guarded"]
    lost = bound(b["natural_distinct"], g["lost"], True)
    removed = bound(b["gap_single"], g["removed"], False)
    gates = dict(
        coverage=len(hosts) >= 144 and min(c["hosts"] for c in fields.values()) >= 30,
        natural=b["natural_distinct"] >= 72 and lost < 0.05,
        stress_single=b["gap_single"] >= 20 and removed > 0.5,
        stress_pair=b["gap_pair"] >= 30 and g["gap_retained"] >= 0.9 * b["gap_pair"],
        workload=g["natural_single"] <= b["natural_single"]
        and g["reviews"] <= b["reviews"],
    )
    return dict(
        overall=overall,
        fields=fields,
        lost_upper=lost,
        removed_lower=removed,
        gates=gates,
        challenge_pass=all(gates.values()),
        production_eligible=False,
    )


def score():
    mf = read(OUT / files[1])
    require(digest(WORK / "labels.json") == mf["labels"])
    reveal = read(WORK / "labels.json")
    result = reduce(mf, read(OUT / files[2]), reveal["truth"])
    save(OUT / files[3], reveal)
    save(OUT / "summary.json", result)
    seal(3, True)
    print(result["overall"], result["gates"])


if __name__ == "__main__":
    idx = ["lock", "commit", "run", "score"].index(sys.argv[1])
    if idx:
        require(read(OUT / files[0]) == versions())
    for i in range(idx):
        seal(i)
    (lock, commit, run, score)[idx]()
