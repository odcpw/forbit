"""Custodian boundary for Study C. Private roots only for preparation and reveal."""

import argparse
import json
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import UTC, date, datetime
from pathlib import Path

import numpy as np
from astropy.time import Time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import forecast
from collect import digest, roster, save

EPOCH = date(1858, 11, 17)


def read(path):
    return json.loads(path.read_bytes())


def encode(obj):
    return (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def provenance():
    files = [
        HERE / n for n in ("Protocol.md", "collect.py", "holdout.py", "forecast.py")
    ]
    files.extend(
        [
            Path(forecast.orbit.__file__),
            HERE / "archive.py",
            HERE.parents[1] / "round-five/motion/collect.py",
        ]
    )
    return {str(p.relative_to(HERE.parents[1])): digest(p.read_bytes()) for p in files}


def visits(rows, stats):
    data = defaultdict(dict)
    for row in rows:
        if row["stn"] != "F51" or row["Obstype"] != "optical":
            continue
        stats["optical"] += 1
        try:
            t = datetime.fromisoformat(row["obstime"])
            ra, dec = float(row["ra"]), float(row["dec"])
            if (
                t.tzinfo is None
                or row["deprecated"]
                or not (0 <= ra < 360 and -90 < dec < 90)
            ):
                raise ValueError
            t = t.astimezone(UTC)
        except (TypeError, ValueError):
            stats["invalid"] += 1
            continue
        if t.year < 2010 or t.year > 2025:
            stats["outside"] += 1
            continue
        day = (t.date() - EPOCH).days
        mjd = float(Time(t).utc.mjd)
        if mjd in data[day]:
            stats["duplicate"] += 1
            continue
        data[day][mjd] = [mjd, ra, dec]
        stats["kept"] += 1
    return {d: sorted(n.values()) for d, n in data.items()}


def candidates(nights, avoid):
    days = sorted(set(nights) - avoid)
    spans = []
    sequences = []
    for a in days:
        rows = nights[a]
        if len(rows) < 3 or not 0.5 <= (rows[-1][0] - rows[0][0]) * 24 <= 6:
            continue
        spans.append(a)
        for b in days:
            if not 1 <= a - b <= 9:
                continue
            for c in [None] + [c for c in days if 1 <= c - a <= 21 and c - b <= 28]:
                sequences.append((c is None, (c or a) - b, a, a - b, b, c))
    return spans, sorted(sequences)


def speed(rows):
    return float(np.linalg.norm(forecast.motion(rows)[1]) / 24)


def prepare(root, history):
    h = history / "exclusions.json"
    s = history / "selection.json"
    sel = read(s)
    if digest(h.read_bytes()) != sel["exclusions"]:
        raise ValueError("history mismatch")
    avoid = set(read(h)["dates"])
    for group in sel["groups"]:
        for choice in group:
            avoid.update(choice["dates"])
    taken = set()
    manifest = roster(root / "tno.json")
    if manifest != read(root / "roster.json"):
        raise ValueError("changed sample")
    receipts = []
    cases = []
    truth = []
    stats = Counter()
    records = Counter()
    losses = Counter()
    for name in manifest:
        path = root / f"mpc-{name}.json"
        stats["roster"] += 1
        if not path.exists():
            losses["missing_response"] += 1
            continue
        rows = read(path)[0]["ADES_DF"]
        if not rows or any(str(r["permid"]) != name for r in rows):
            raise ValueError("wrong object")
        receipts.append(digest(path.read_bytes()))
        nights = visits(rows, records)
        if not nights:
            losses["no_F51"] += 1
            continue
        spans, seq = candidates(nights, set())
        clear, free = candidates(nights, avoid)
        stats["any_anchor_before_dates"] += bool(spans)
        stats["any_pair_before_dates"] += bool(seq)
        stats["any_triple_before_dates"] += bool(seq and not seq[0][0])
        stats["any_anchor_after_dates"] += bool(clear)
        stats["any_pair_after_dates"] += bool(free)
        stats["any_triple_after_dates"] += bool(free and not free[0][0])
        # Census only. No use of alternate rates to choose forecast cases.
        rates = {a: speed(nights[a]) for a in spans}
        stats["any_in_band_before_dates"] += any(1 <= v <= 8 for v in rates.values())
        stats["any_in_band_after_dates"] += any(1 <= rates[a] <= 8 for a in clear)
        for group, options in (("before", seq), ("after", free)):
            stats[f"in_band_pair_{group}_dates"] += any(
                1 <= rates[q[2]] <= 8 for q in options
            )
            stats[f"in_band_triple_{group}_dates"] += any(
                not q[0] and 1 <= rates[q[2]] <= 8 for q in options
            )
        if not spans:
            losses["no_anchor_span"] += 1
        elif not seq:
            losses["no_earlier_measurement_in_window"] += 1
        elif not free:
            losses["history_dates"] += 1
        else:
            _, available = candidates(nights, avoid | taken)
            if not available:
                losses["shared_dates"] += 1
                continue
            _, _, a, _, b, c = available[0]
            if not 1 <= rates[a] <= 8:
                losses["anchor_speed"] += 1
                continue
            test = [b] + ([c] if c else [])
            taken.update([a, *test])
            cases.append(
                {"anchor": nights[a], "times": [nights[k][0][0] for k in test]}
            )
            truth.append([nights[k] for k in test])
            stats["assigned"] += 1
            stats["earlier_three_or_more"] += int(len(nights[b]) >= 3)
            stats["with_third"] += int(bool(c))
            stats["all_three_nights_three_or_more"] += int(
                bool(c and min(len(nights[b]), len(nights[c])) >= 3)
            )
    save(root / "questions.json", encode(cases))
    save(root / "answers.json", encode(truth))
    predictions = subprocess.check_output(
        [sys.executable, "-BI", str(HERE / "forecast.py")], input=encode(cases)
    )
    save(root / "forecasts.json", predictions)
    hashes = {
        p.name: digest(p.read_bytes())
        for p in [
            h,
            s,
            *(
                root / f"{n}.json"
                for n in ("questions", "answers", "forecasts", "tno", "roster")
            ),
        ]
    }
    hashes["mpc_responses"] = digest(encode(receipts))
    return {
        "source": provenance(),
        "inputs": hashes,
        "census": stats,
        "excluded": losses,
        "measurements": records,
    }


def reveal(root, history):
    if prepare(root, history) != read(HERE / "lock.json"):
        raise ValueError("lock mismatch")
    records = []
    for case, answers, forecasts in zip(
        *(read(root / f"{n}.json") for n in ("questions", "answers", "forecasts")),
        strict=True,
    ):
        votes = []
        for night, pred in zip(answers, forecasts, strict=True):
            coord = forecast.direction(night[0][1:])
            cell = forecast.cell(
                forecast.projected(coord, forecast.axes(case["anchor"]))
            ).tolist()
            votes.append(
                {
                    "linear": cell in pred[0],
                    "orbit": cell in pred[1],
                    "empty": not pred[1],
                    "three": len(night) >= 3,
                }
            )
        records.append(votes)
    return records


def tally(rows):
    return {
        "cases": len(rows),
        "linear": sum(r["linear"] for r in rows),
        "orbit": sum(r["orbit"] for r in rows),
        "both": sum(r["linear"] and r["orbit"] for r in rows),
        "neither": sum(not (r["linear"] or r["orbit"]) for r in rows),
        "empty_orbit": sum(r["empty"] for r in rows),
    }


def recount():
    lock = read(HERE / "lock.json")
    records = read(HERE / "votes.json")
    c = lock["census"]
    archive = read(HERE / "availability.json")
    checks = archive["per_case"]
    for item, images in zip(records, checks, strict=True):
        if len(item) != len(images) or len(item) not in (1, 2):
            raise ValueError("archive and forecast nights differ")
        for vote in item:
            if any(type(v) is not bool for v in vote.values()) or (
                vote["empty"] and vote["orbit"]
            ):
                raise ValueError("invalid comparison")
    if archive["earlier"] != Counter(r[0] for r in checks) or archive[
        "third"
    ] != Counter(r[1] for r in checks if len(r) == 2):
        raise ValueError("image audit tally mismatch")
    first = [x[0] for x in records]
    third = [x[1] for x in records if len(x) == 2]
    if (
        lock["source"] != provenance()
        or len(records) + sum(lock["excluded"].values()) != c["roster"]
        or len(records) != c.get("assigned", 0)
        or len(third) != c.get("with_third", 0)
        or sum(r["three"] for r in first) != c.get("earlier_three_or_more", 0)
        or sum(all(r["three"] for r in rec) for rec in records if len(rec) == 2)
        != c.get("all_three_nights_three_or_more", 0)
    ):
        raise ValueError("inconsistent study")
    joint = {
        k: sum(all(r[k] for r in rec) for rec in records if len(rec) == 2)
        for k in ("linear", "orbit")
    }
    return {"earlier": tally(first), "third": tally(third), "joint": joint}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--freeze", action="store_true")
    cli.add_argument("--private", type=Path)
    cli.add_argument("--history", type=Path)
    args = cli.parse_args()
    if args.private and args.history:
        if args.private.resolve().is_relative_to(HERE.parents[2]):
            raise ValueError("private root outside Git required")
        result = (prepare if args.freeze else reveal)(args.private, args.history)
    elif args.private or args.history or args.freeze:
        cli.error("specify both --private and --history")
    else:
        result = recount()
    sys.stdout.buffer.write(encode(result))
