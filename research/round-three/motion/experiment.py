"""Run development checks, then commit held inputs, predict without keys, reveal once."""

import os, json, secrets, sys, time, hashlib, random, platform
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from bank import ARMS, BUDGET, search, observer
from fetch import ROOT, CACHE, FIELDS, target, records, sha

RUN = Path(os.environ.get("MOTION3_OUT", ROOT / "results"))
PRIVATE = Path(os.environ.get("MOTION3_PRIVATE", CACHE / "private"))


def raw(x):
    return (
        json.dumps(x, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()
        + b"\n"
    )


def digest(x):
    return hashlib.sha256(raw(x)).hexdigest()


def load(name):
    return json.loads((RUN / (name + ".json")).read_bytes())


def save(name, obj):
    p = RUN / (name + ".json")
    if p.exists() and p.read_bytes() != raw(obj):
        raise RuntimeError(f"changed output {name}")
    p.write_bytes(raw(obj))
    print(name, sha(p), flush=True)


def now():
    return datetime.now(timezone.utc).isoformat()


def code():
    return {
        f: sha(ROOT / f)
        for f in [
            "bank.py",
            "experiment.py",
            "inject.py",
            "objects.py",
            "fetch.py",
            "geometry.py",
            "images.json",
            "protocol.md",
            "reduce.py",
        ]
    }


def inputs():
    return {p.name: sha(p) for p, _ in records()}


def freeze():
    import scipy, astropy

    if (RUN / "lock.json").exists():
        raise RuntimeError("already frozen")
    save(
        "lock",
        dict(
            utc=now(),
            code=code(),
            inputs=inputs(),
            versions=[
                platform.python_version(),
                np.__version__,
                scipy.__version__,
                astropy.__version__,
            ],
        ),
    )


def build(secret, development):
    from inject import scene, background
    from objects import circular, pairs, numbers

    maps = background()
    pilot = FIELDS[:1]
    roster = pilot if development else FIELDS[1:]
    # Exclude any numbered object in the entire development matching pool.
    blocked = set() if development else numbers("dev") | {44050, 7414, 26330}
    rng = random.Random(secret)
    data = {}
    truth = {}
    counts = {}
    for field in roster:
        name, _, _, day = field
        jd = target(day)
        pool = [p for p in pairs(name) if p[0] not in blocked]
        rng.shuffle(pool)
        n = min(len(pool) // 4, 30)
        counts[name] = dict(available=len(pool), selected=n * 4)
        for kind, number in [("catalog", n * 4), ("circular", 64)]:
            strengths = [0.0, 2.5, 3.5, 5.0] * (number // 4)
            rng.shuffle(strengths)
            for level in strengths:
                g = np.random.default_rng(rng.getrandbits(128))
                if kind == "catalog":
                    identity, xy, mu, actual = pool.pop()
                    blocked.add(identity)
                else:
                    xy, mu, actual = circular(field, g)
                x, meta, t = scene(maps, jd, xy, mu, actual, g, level)
                key = "%032x" % rng.getrandbits(128)
                path = PRIVATE / (key + ".npy")
                with path.open("wb") as f:
                    np.save(f, x)
                row = dict(
                    sha=sha(path),
                    meta=meta,
                    order=random.Random(key).sample(list(ARMS), len(ARMS)),
                )
                data[key] = row
                truth[key] = dict(
                    field=name, kind=kind, level=level, track=t if level else None
                )
    return data, truth, counts


def prepare(development):
    if (RUN / "commit.json").exists():
        raise RuntimeError("already committed")
    if os.environ.get("MOTION3_REPLAY"):
        secret = json.loads(Path(os.environ["MOTION3_REPLAY"]).read_bytes())["seed"]
    else:
        secret = "development-round3" if development else secrets.token_hex(32)
    result, truth, counts = build(secret, development)
    hidden = dict(truth=truth, seed=secret, counts=counts)
    (PRIVATE / "keys.json").write_bytes(raw(hidden))
    save(
        "commit",
        dict(
            utc=now(),
            lock=None if development else digest(load("lock")),
            hidden=digest(hidden),
            data=result,
        ),
    )


def infer():
    c = load("commit")
    output = {}
    elapsed = {m: 0.0 for m in ARMS}
    # Warm the shared observer geometry cache before measuring methods.
    for f in FIELDS:
        observer(target(f[3]))
    start = time.perf_counter()
    for key, v in sorted(c["data"].items()):
        path = PRIVATE / (key + ".npy")
        if sha(path) != v["sha"]:
            raise RuntimeError("changed images")
        a = np.load(path, allow_pickle=False)
        row = {}
        for arm in v["order"]:
            t = time.process_time_ns()
            row[arm] = search(a, v["meta"], arm)
            elapsed[arm] += (time.process_time_ns() - t) * 1e-9
        output[key] = row
    save(
        "predictions",
        dict(
            utc=now(),
            commit=digest(c),
            pred=output,
            seconds=elapsed,
            wall=time.perf_counter() - start,
        ),
    )


def reveal():
    from reduce import analyze

    c, p = load("commit"), load("predictions")
    h = json.loads((PRIVATE / "keys.json").read_bytes())
    if (
        digest(h) != c["hidden"]
        or p["commit"] != digest(c)
        or c["data"].keys() != p["pred"].keys()
    ):
        raise RuntimeError("broken seal")
    save("reveal", dict(utc=now(), predictions=digest(p), **h))
    summary = analyze(p, h, BUDGET)
    save("summary", summary)
    print(summary["totals"], summary["gates"])


if __name__ == "__main__":
    RUN.mkdir(exist_ok=True, parents=True)
    PRIVATE.mkdir(exist_ok=True, parents=True, mode=0o700)
    op = sys.argv[1]
    if op == "dev":
        if not os.environ.get("MOTION3_OUT") or not os.environ.get("MOTION3_PRIVATE"):
            raise RuntimeError("set development directories")
        prepare(True)
        infer()
        reveal()
    elif op == "lock":
        freeze()
    else:
        lock = load("lock")
        if lock["code"] != code() or lock["inputs"] != inputs():
            raise RuntimeError("frozen data changed")
        if op != "commit" and digest(lock) != load("commit")["lock"]:
            raise RuntimeError("wrong lock")
        if op == "commit":
            prepare(False)
        elif op == "infer":
            infer()
        elif op == "reveal":
            reveal()
        else:
            raise ValueError(op)
