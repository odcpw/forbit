"""After scoring, compare the early P and its doubled period to the prior catalogue."""

import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from score import vote


def load(path):
    return json.loads(path.read_bytes())


def link(prior, multiples=False):
    seal = load(HERE.parents[2] / "round-eleven/timing/seal.json")
    roster = prior / "roster.json"
    if hashlib.sha256(roster.read_bytes()).hexdigest() != seal["roster"]:
        raise ValueError("enrollment")
    doc = load(roster)
    forecasts = load(prior / "predictions.json")
    source = prior / "pool.json"
    if (
        hashlib.sha256(source.read_bytes()).hexdigest() != doc["pool"]
        or hashlib.sha256(
            json.dumps(forecasts, sort_keys=True, allow_nan=False).encode()
        ).hexdigest()
        != seal["predictions"]
    ):
        raise ValueError("input mismatch")
    known = defaultdict(list)
    for tab, key, field in (("eb", "tess_id", "period"), ("toi", "tid", "pl_orbper")):
        path = prior.parents[1] / "reserve10/catalogs" / (tab + ".csv")
        if hashlib.sha256(path.read_bytes()).hexdigest() != load(source)["inputs"][tab]:
            raise ValueError("different catalogue")
        with path.open() as stream:
            for r in csv.DictReader(stream):
                if tab == "eb":
                    group = "EB"
                elif r["tfopwg_disp"] in ("KP", "CP"):
                    group = "KP_CP"
                elif r["tfopwg_disp"] == "PC":
                    group = "PC"
                else:
                    continue
                q = float(r[field] or 0)
                if q > 0:
                    known[group, int(r[key])].append(q)
    out = []
    for (group, _, tic, _), forecast in zip(doc["chosen"], forecasts, strict=True):
        p = forecast[1][0]
        ratios = [p / q for q in known[group, int(tic)]]
        if multiples:
            # Post-result stress check. Does folding twice as long simply skip
            # an integer number of already catalogued cycles?
            near = {
                n
                for n in range(1, 9)
                if any(abs(2 * z / n - 1) <= 0.01 for z in ratios)
            }
            out.append(
                str(min(near))
                if len(near) == 1
                else "multiple"
                if near
                else "other"
                if ratios
                else "unknown"
            )
            continue
        matches = [
            k for k in (0.5, 1, 2) if any(abs(z * k - 1) <= 0.01 for z in ratios)
        ]
        out.append(
            "multiple"
            if len(matches) > 1
            else str(matches[0])
            if matches
            else "other"
            if ratios
            else "unknown"
        )
    return out


def recount():
    records = load(HERE / "votes.json")["rows"]
    labels = load(HERE / "catalogue.json")
    result = defaultdict(Counter)
    for r, label in zip(records, labels, strict=True):
        status = vote(r, "primary")
        if status is None:
            continue
        for g in ("all", r["group"]):
            result[g][("supported" if status[1] == 1 else "other") + "/" + label] += 1
    counts = defaultdict(Counter)
    for row, nxt, n in zip(
        records,
        load(HERE / "follow.json")["rows"],
        load(HERE / "multiples.json"),
        strict=True,
    ):
        pair = [vote(v, "primary") for v in (row, nxt)]
        if all(x is not None for x in pair):
            counts["both_eligible"][n] += 1
            if all(x[1] == 1 for x in pair):
                counts["repeated"][n] += 1
    return {"first": result, "cycle_counts": counts}


if __name__ == "__main__":
    print(
        json.dumps(
            link(Path(sys.argv[1]), sys.argv[2:] == ["--multiples"])
            if len(sys.argv) > 1
            else recount(),
            sort_keys=True,
            indent=2,
        )
    )
