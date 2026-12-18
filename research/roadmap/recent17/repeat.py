"""Operator replay for selected historical Kepler records and an anonymous recount."""

import csv
import hashlib
import json
import sys
from pathlib import Path
from types import FunctionType

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "extended"))
import recount
import replay

require, sha = replay.require, replay.sha


def read(path):
    return json.loads(path.read_bytes())


def save(path, doc):
    with path.open("x") as f:
        json.dump(doc, f, sort_keys=True, allow_nan=False, separators=(",", ":"))
        f.write("\n")


def seal(values):
    # Use the order of the archived curve hashes throughout.
    records = [json.dumps(x, allow_nan=False, sort_keys=True) for x in values]
    return hashlib.sha256(json.dumps(records).encode()).hexdigest()


def check():
    lock = read(HERE / "lock.json")
    for name, h in lock["sources"].items():
        require(sha(HERE / name) == h, "changed source")
    return lock


def frame(work):
    lock = check()
    require(sha(work / "frame.json") == lock["frame"], "roster")
    rows = read(work / "frame.json")
    require(len(rows) == len({r["kic"] for r in rows}) == lock["hosts"], "count")
    for r in rows:
        f = work / "fits" / (r["ident"] + ".fits")
        require(f.stat().st_size == r["size"] and sha(f) == r["sha256"], "input")
    return sorted(rows, key=lambda r: r["sha256"])


def history(rows, geometry, previous):
    panel = HERE.parent / "geometry"
    inputs = read(panel / "enrollment.json")["inputs"]
    for k in ("snapshot.json", "exclude.json", "selection.json"):
        require(sha(geometry / k) == inputs[k], "historical selection")
    require(
        sha(geometry / "real/key.json")
        == read(panel / "receipt.json")["reference_key"],
        "reference list",
    )
    require(
        sha(previous / "sample.json")
        == "6fb13b5dd8b90385fdc681eca8c222044297095708a51bdde8db440aa37d2c97",
        "previous 22",
    )
    exclude = set(
        map(int, read(geometry / "exclude.json") + read(geometry / "selection.json"))
    )
    exclude.update(int(v["kic"]) for v in read(geometry / "real/key.json").values())
    xy = {int(k): (ra, dec) for k, ra, dec, *_ in read(geometry / "snapshot.json")}

    def sky(ids):
        u, v = np.deg2rad(np.array([xy[int(k)] for k in ids])).T
        return np.column_stack(
            [np.cos(v) * np.cos(u), np.cos(v) * np.sin(u), np.sin(v)]
        )

    def arcsec(chord):
        return np.rad2deg(2 * np.arcsin(chord / 2)) * 3600

    here = sky(r["kic"] for r in rows)
    earlier = sky(r["kic"] for r in read(previous / "sample.json"))
    distance = arcsec(cKDTree(sky(sorted(exclude))).query(here)[0])
    groups = [
        "prior" if r["kic"] in exclude else "near" if d <= 60 else "other"
        for r, d in zip(rows, distance, strict=True)
    ]
    info = {
        "tracked": len(exclude),
        "within60": int(sum(distance <= 60)),
        "within180": int(sum(distance <= 180)),
        "min_prior_day": round(float(arcsec(cKDTree(earlier).query(here)[0]).min()), 2),
        "min_pair": round(
            float(arcsec(cKDTree(here).query(here, 2)[0][:, 1]).min()), 2
        ),
    }
    return groups, info


def freeze(work, geometry, previous):
    rows = frame(work)
    groups, info = history(rows, geometry, previous)
    require(sha(previous / "kebc") == check()["kebc"], "catalogue")
    save(work / "groups.json", groups)
    save(
        HERE / "design.json",
        {
            "lock": sha(HERE / "lock.json"),
            "script": sha(Path(__file__)),
            "groups": sha(work / "groups.json"),
            "sky": info,
        },
    )


def choice(test):
    return [test["divisor"], test["train"]] if test else None


def choose(work):
    options = []
    for row in frame(work):
        f = work / "fits" / (row["ident"] + ".fits")
        with replay.fits.open(f, memmap=False) as hd:
            require(
                hd[0].header["KEPLERID"] == row["kic"]
                and hd[1].name == "LIGHTCURVE_STITCHED",
                "target",
            )
            data = hd[1].data
            x = replay.vetting.samples(data[data["QUARTER"] <= 11])
        x = x[:, np.argsort(x[0])]
        require(np.all(x[4] <= 11), "late leakage")
        e = row["ext"]
        test = replay.masked(x, e["period"], e["epoch"], e["hours"] / 24)
        require(test is None or test["late"] is None, "unexpected late output")
        options.append(choice(test))
    save(work / "choices.json", options)
    save(
        HERE / "choices.json",
        {"design": sha(HERE / "design.json"), "early": seal(options)},
    )


def assess(work, previous):
    catalogue = previous / "kebc"
    require(sha(catalogue) == check()["kebc"], "catalogue")
    eb = {}
    with catalogue.open() as stream:
        for r in csv.reader(stream):
            if r and r[0].isdigit():
                eb.setdefault(int(r[0]), []).append(float(r[1]))
    # Defer external products until the census and eligibility are sealed.
    measure = FunctionType(
        replay.remeasure.__code__, dict(vars(replay), detail=lambda *_: True)
    )
    picks = read(work / "choices.json")
    require(seal(picks) == read(HERE / "choices.json")["early"], "early digest")
    out = []
    for r, pick in zip(frame(work), picks, strict=True):
        v = measure(work, r, eb, {})
        require(choice(v["intervening"]) == pick, "different early choice")
        v["further"] = v.pop("follow", False)
        out.append(v)
    save(work / "decisions.json", out)
    save(
        HERE / "seal.json",
        {"choices": sha(HERE / "choices.json"), "decisions": seal(out)},
    )


def verify(stage):
    check()
    require(
        sha(Path(__file__)) == read(HERE / "design.json")["script"], "operator source"
    )
    for key in ("design", "choices", "seal", "join"):
        if key == stage:
            break
        parent = {
            "design": "lock",
            "choices": "design",
            "seal": "choices",
            "join": "seal",
        }[key]
        require(
            read(HERE / (key + ".json"))[parent] == sha(HERE / (parent + ".json")),
            "chain",
        )


def reveal(work):
    groups = read(work / "groups.json")
    require(
        sha(work / "groups.json") == read(HERE / "design.json")["groups"], "history"
    )
    decisions = read(work / "decisions.json")
    require(seal(decisions) == read(HERE / "seal.json")["decisions"], "results")
    rows = [{"group": g, "result": v} for g, v in zip(groups, decisions, strict=True)]
    save(HERE / "votes.json", rows)
    save(
        HERE / "join.json",
        {"seal": sha(HERE / "seal.json"), "votes": sha(HERE / "votes.json")},
    )


def report():
    require(
        sha(HERE / "votes.json") == read(HERE / "join.json")["votes"], "vote integrity"
    )
    rows = read(HERE / "votes.json")
    votes = [r["result"] for r in rows]
    require(seal(votes) == read(HERE / "seal.json")["decisions"], "decision integrity")
    require(
        seal(choice(v["intervening"]) for v in votes)
        == read(HERE / "choices.json")["early"],
        "early integrity",
    )
    groups = [r["group"] for r in rows]
    require(
        hashlib.sha256(
            (json.dumps(groups, separators=(",", ":")) + "\n").encode()
        ).hexdigest()
        == read(HERE / "design.json")["groups"],
        "history counts",
    )

    def summary(include):
        chosen = [v for g, v in zip(groups, votes, strict=True) if g in include]
        info = recount.summarize({"rows": chosen})
        info.pop("further_checks")
        info["eligible"] = sum(v["further"] for v in chosen)
        return info

    return {
        "all": summary(("other", "near", "prior")),
        "outside_prior": summary(("near", "other")),
        "outside_60": summary(("other",)),
        "prior": summary(("prior",)),
        "follow": [i for i, v in enumerate(votes, 1) if v["further"]],
    }


if __name__ == "__main__":
    if len(sys.argv) == 1:
        verify("report")
        print(json.dumps(report(), sort_keys=True, indent=2))
    else:
        stage = sys.argv[1]
        if stage != "design":
            verify(stage)
        {"design": freeze, "choices": choose, "seal": assess, "join": reveal}[stage](
            *map(Path, sys.argv[2:])
        )
