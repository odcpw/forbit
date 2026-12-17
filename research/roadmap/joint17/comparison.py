"""Post-reveal interpretation only. How much did the older decision rule cost?

Keep its shorter-period requirements. Remove the equivalence veto alone,
then use the joint method's two score cuts on the older depth differences.
Neither counterfactual participated in the blind decision.
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "harmonic")]
import diagnostic
from enroll import read, sha, write
from integrity import check


def alternative(job):
    path, digest, found = job
    if sha(path) != digest:
        raise ValueError("packet changed")
    with np.load(path, allow_pickle=False) as data:
        t, y, q = data["t"], data["y"], data["q"]
        keep = np.isfinite(t + y) & (y > 0)
        t, y, q = t[keep], y[keep], q[keep]
        for j in np.unique(q):
            y[q == j] /= np.median(y[q == j])

        def apply(clock):
            out = diagnostic.diagnose(t, (1 - y) * 1e6, q, *clock)
            if out is None:
                return None
            n, a, b = out
            flag = diagnostic.decision(out)
            short = flag in ("repeat", "extra", "unresolved")
            low = min(a[7], b[7])
            return [
                [n, short, flag == "extra"],
                short and low >= 3,
                bool(short and low >= 1.25 and (a[7] + b[7]) / np.sqrt(2) >= 3.5),
            ]

        return [apply(data["clock"]), apply(found) if found else None]


def recompute(packet):
    check()
    receipt = read(HERE / "seal.json")
    if (
        sha(packet / "receipt.json") != receipt["receipt"]
        or sha(packet / "predictions.json") != receipt["predictions"]
    ):
        raise ValueError("wrong packet")
    if sha(packet / "tasks.json") != read(packet / "receipt.json")["tasks"]:
        raise ValueError("wrong tasks")
    predictions = read(packet / "predictions.json")
    jobs = {}
    for token, digest in read(packet / "tasks.json").items():
        if predictions[token]:
            f = predictions[token]["found"]
            jobs[token] = (
                packet / (token + ".npz"),
                digest,
                f["clock"] if f and not f["flags"] else None,
            )
    with ProcessPoolExecutor(2) as pool:
        return dict(zip(jobs, pool.map(alternative, jobs.values()), strict=True))


def align(work, scores):
    if sha(work / "answers.json") != read(work / "packet/receipt.json")["answers"]:
        raise ValueError("key changed")
    rows = []
    for vote, key in zip(
        read(HERE / "votes.json"), read(work / "answers.json"), strict=True
    ):
        row = {}
        for arm, v in vote["arms"].items():
            a, b = scores.pop(key["tokens"][arm], [None, None])
            f = v and v["found"]
            for result, prior in [
                (a, v["known"]["prior"] if v else None),
                (b, f["pred"]["prior"] if f and f["accepted"] else None),
            ]:
                if (result and result[0]) != prior:
                    raise ValueError("earlier decisions did not reproduce")
            # Keep the two decisions only where the older method saw a short clock.
            for route, result in [("known", a), ("accepted", b)]:
                if result and result[0][1]:
                    row[arm + "_" + route] = result[1:]
        rows.append(row)
    if scores:
        raise ValueError("unmatched cases")
    return rows


def compare(rows, route):
    def get(v, alt, arm):
        x = v["arms"][arm]
        if not x:
            return False, False
        f = x["found"]
        if route == "accepted" and (not f or not f["accepted"]):
            return False, False
        p = (x["known"] if route == "known" else f["pred"])["prior"]
        if not p or not p[1]:
            return False, False
        right = p[0] == v["n"] and (route == "known" or f["clock"])
        return right, alt[arm + "_" + route][j]

    result = {}
    for j, label in enumerate(["no_equivalence_veto", "joint_score_cuts"]):
        paired = single = pure = variable = 0
        for v, alt in rows:
            ok, call = get(v, alt, "pure")
            valid, extra = get(v, alt, "faint")
            pure += call
            variable += get(v, alt, "variable")[1]
            single += valid and extra
            paired += valid and extra and ok and not call
        result[label] = {
            "paired": paired,
            "correct_faint": single,
            "pure_calls": pure,
            "variable_calls": variable,
        }
    return result


if __name__ == "__main__":
    if sys.argv[1:2] == ["--score"]:
        print(json.dumps(recompute(Path(sys.argv[2]))))
    else:
        path = HERE / "comparison.json"
        if sys.argv[1:2] == ["--align"]:
            write(path, align(Path(sys.argv[2]), read(Path(sys.argv[3]))))
        rows = list(zip(read(HERE / "votes.json"), read(path), strict=True))
        print(
            json.dumps({k: compare(rows, k) for k in ("known", "accepted")}, indent=2)
        )
