"""Early-only reseeding from completed trials. Stage only changes for a fixed check."""

import hashlib
import io
import json
import re
import subprocess
import sys
import tarfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from proposal import propose

PANELS = ("lattice", "rivals", "uncertainty", "detuning", "geometry")


def read(path):
    return json.loads(path.read_bytes())


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def checked(path, expected):
    data = path.read_bytes()
    require(digest(data) == expected, "hash mismatch on " + path.name)
    return json.loads(data)


def panel(name, root):
    public = HERE.parent / name
    seal = read(public / "seal.json")
    receipt = checked(root / "packet/receipt.json", seal["receipt.json"])
    tasks = checked(root / "packet/tasks.json", receipt["tasks"])
    forecasts = checked(root / "forecasts.json", seal["forecasts.json"])
    require(forecasts.keys() == tasks.keys(), "task membership")
    return tasks, forecasts, receipt


def arrays(root, tokens):
    remaining = set(tokens)
    require(all(re.fullmatch("[0-9a-f]{64}", k) for k in remaining), "bad token")
    archive = root / "packet.tar.zst"
    if archive.exists():
        with subprocess.Popen(
            ["zstd", "-qdc", archive], stdout=subprocess.PIPE
        ) as proc:
            with tarfile.open(fileobj=proc.stdout, mode="r|") as f:
                for m in f:
                    token = Path(m.name).stem
                    if token in remaining:
                        require(m.isfile() and m.name == f"packet/{token}.npz", "path")
                        remaining.remove(token)
                        yield token, f.extractfile(m).read()
            proc.stdout.read()
            require(proc.wait() == 0, "zstd")
    else:
        for token in sorted(tokens):
            remaining.remove(token)
            yield token, (root / "packet" / (token + ".npz")).read_bytes()
    require(not remaining, "missing observations")


def one(job):
    token, data, expected, r, folder = job
    require(digest(data) == expected, "changed photometry")
    with np.load(io.BytesIO(data), allow_pickle=False) as f:
        t, y, q = (f[k] for k in ("t", "y", "q"))
    mask = (q <= 11) & np.isfinite(t + y) & (y > 0)
    t, y, q = (x[mask] for x in (t, y, q))
    for quarter in np.unique(q):
        y[q == quarter] /= np.median(y[q == quarter])
    old = r["refits"][r["winners"][1]]
    clock, info = propose(t, (1 - y) * 1e6, q, r["refits"][:6], old, r["info"])
    if clock is not None:
        with (folder / (token + ".npz")).open("xb") as f:
            f.write(data)
    return token, (clock, info)


def run(root, dest, name):
    require(name in PANELS, "panel")
    tasks, pred, _ = panel(name, root)
    folder = dest / name
    folder.mkdir()
    tokens = {
        k
        for k, p in pred.items()
        if p
        and p["info"]["reason"] == "unsupported_train"
        and p["info"]["step"] is None
    }
    # Read a bounded number of inputs. A full panel can be several GiB.
    out = {}
    with ProcessPoolExecutor(2) as pool:
        pending = []
        for token, data in arrays(root, tokens):
            pending.append(
                pool.submit(one, (token, data, tasks[token], pred[token], folder))
            )
            if len(pending) >= 8:
                out.update([pending.pop(0).result()])
        out.update(f.result() for f in pending)
    require(out.keys() == tokens, "incomplete replay")
    changed = {
        k: [tasks[k], clock, pred[k]["refits"][pred[k]["winners"][1]]]
        for k, (clock, _) in out.items()
        if clock is not None
    }
    for path, doc in (
        (folder / "changes.json", changed),
        (dest / (name + ".json"), out),
    ):
        with path.open("x") as f:
            json.dump(doc, f, sort_keys=True, allow_nan=False)
    print(name, "attempted", len(out), "changed", len(changed), flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
