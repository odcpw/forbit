"""Prepare four paired versions of each archived star. Operator only."""

import hashlib
import hmac
import io
import json
import secrets
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / k) for k in ("residual17", "joint17")]
from inject import render
from retired import arrays, checked, digest, panel, read, require

ARMS = ("neither", "long", "short", "both")


def write(path, value):
    with path.open("x") as f:
        json.dump(value, f, sort_keys=True, allow_nan=False, separators=(",", ":"))
        f.write("\n")


def sources():
    return {
        k: digest((HERE / k).read_bytes())
        for k in (
            "Protocol.md",
            "make.py",
            "search_again.py",
            "count.py",
            "../residual17/retired.py",
            "../joint17/inject.py",
            "../geometry/join.json",
            "../detuning/restart.json",
            "../uncertainty/lock.json",
        )
    }


def simulate(t, rng):
    u = rng.uniform

    def dip(lo, hi, a, b, bottom, top):
        p = u(lo, hi)
        h, width = u(0, p), u(a, b)
        shape = (u(0.215, 0.30), u(0, 0.65), u(0.2, 0.5), u(0.05, 0.25))
        curve, loss = render(t, p, h, width, shape, (0, 1, 0))
        depth = np.exp(u(np.log(bottom), np.log(top))) * 1e-6
        return curve * depth, depth / loss, [p, h, width]

    x, a, target = dip(65, 180, 0.12, 0.28, 400, 3000)
    y, b, _ = dip(1.7, 17, 0.09, 0.24, 2000, 16000)
    require(a + b <= 1, "dilution")
    return [np.zeros_like(t), x, y, x + y], target


def pack(folder, tag, values):
    path = folder / (tag + ".npz")
    with path.open("xb") as f:
        np.savez(f, **values)
    return digest(path.read_bytes())


def make(root, dest, seed):
    tasks, _, receipt = panel("geometry", root)
    answers = checked(root / "answers.json", receipt["answers"])[:100]
    keys = {a["tokens"]["untouched"]: i for i, a in enumerate(answers)}
    require(len(keys) == 100, "duplicate")
    early, late = {}, {}
    for name in ("early", "late"):
        (dest / name).mkdir()
    labels = {}

    def code(n, kind):
        return hmac.new(seed, f"{n}/{kind}".encode(), hashlib.sha256).hexdigest()

    for token, data in arrays(root, {k for k in keys if tasks[k] is not None}):
        require(digest(data) == tasks[token], "archived observations")
        i = keys[token]
        with np.load(io.BytesIO(data), allow_pickle=False) as f:
            fields = {k: f[k] for k in ("t", "y", "e", "sap", "q")}
        profiles, target = simulate(
            fields["t"], np.random.default_rng(int(code(i, "draw"), 16))
        )
        tags = []
        for kind, profile in zip(ARMS, profiles, strict=True):
            tag = code(i, kind)
            tags.append(tag)
            values = dict(
                fields, y=fields["y"] * (1 - profile), sap=fields["sap"] * (1 - profile)
            )
            first = fields["q"] <= 11
            for d, mask, name in ((early, first, "early"), (late, ~first, "late")):
                d[tag] = pack(dest / name, tag, {k: v[mask] for k, v in values.items()})
        labels[i] = [tags, target]
    for i in range(100):
        if i in labels:
            continue
        tags = [code(i, k) for k in ARMS]
        labels[i] = [tags, None]
        for tag in tags:
            early[tag] = late[tag] = None
    require(len(labels) == 100 and len(early) == len(late) == 400, "membership")
    for k, d in (
        ("early", early),
        ("late", late),
        ("answers", [labels[i] for i in range(100)]),
    ):
        write(dest / (k + ".json"), d)
    write(
        HERE / "inputs.json",
        {
            "design": digest((HERE / "design.json").read_bytes()),
            **{
                k: digest((dest / (k + ".json")).read_bytes())
                for k in ("early", "late", "answers")
            },
        },
    )


if __name__ == "__main__":
    root, dest = map(Path, sys.argv[2:4])
    if sys.argv[1] == "lock":
        seed = secrets.token_bytes(32)
        with (dest / "seed").open("xb") as f:
            f.write(seed)
        write(HERE / "design.json", {"seed": digest(seed), "sources": sources()})
    elif sys.argv[1] == "make":
        seed = (dest / "seed").read_bytes()
        require(
            read(HERE / "design.json") == {"seed": digest(seed), "sources": sources()},
            "lock",
        )
        make(root, dest, seed)
    else:
        raise ValueError("stage")
