"""Choose an archive visit before opening its photometry, then replay the decision."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from multiprocessing import get_context
import io
from collections import Counter
import json
import os
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import clocks
import store


def signature(times, clock):
    p = clock["period"]
    x = np.abs((times - clock["epoch"] + p / 2) % p - p / 2)
    return (x < clock["duration"] / 2).astype(float)


def leverage(times, precision, choice, rival):
    """KL for two fixed dip templates after removing an unknown constant level."""
    difference = signature(times, choice)
    if rival is not None:
        difference -= signature(times, rival)
    if not len(times) or not precision.sum():
        return 0.0
    centered = difference - np.average(difference, weights=precision)
    return float(0.5 * np.dot(precision, centered**2))


def schedule(first, periods, inventory):
    """Rank manifest entries using the original Kepler proposals and time windows only."""
    return from_options(first, clocks.compare([first], periods)[0], inventory)


def from_options(first, options, inventory):
    """Use the same frozen K proposals for paired scheduling experiments."""
    if not options or options[0]["alternatives"]:
        return None
    lead = options[0]
    # Keep even a suspect runner-up as a falsification target. A single
    # proposed clock can only be tested against a constant source.
    rival = next(
        (f for f in options[1:] if abs(f["period"] / lead["period"] - 1) > 0.001), None
    )
    depth = lead["diagnostics"]["K"]["depth"]
    noise = max(0.001, 3 * np.median(first[3]))
    if depth <= 0:
        return None
    earliest = min(inventory, key=lambda v: (v["start"], v["sector"]))
    candidates = []
    for item in inventory:
        if item["bytes"] > earliest["bytes"]:
            continue
        grid = np.arange(item["start"], item["end"], 1 / 48)
        # Equal noise and a conservative half-depth across all proposed visits.
        w = np.full(len(grid), (depth / (2 * noise)) ** 2)
        gain = min(leverage(grid, w, lead, None), leverage(grid, w, lead, rival))
        candidates.append((gain / item["bytes"], -item["start"], item["sector"]))
    pick = max(candidates)
    return dict(
        lead=lead,
        rival=rival,
        first=earliest["sector"],
        selected=pick[2],
        expected_per_byte=float(pick[0]),
    )


def metadata(meta):
    # No measured scatter, counts of in-transit points or depths.
    return [
        dict(
            sector=s["sector"],
            start=s["start"],
            end=s["end"],
            bytes=meta["inputs"][f"cut{s['sector']:04}"]["bytes"],
        )
        for s in meta["quality"]
    ]


def rows(path):
    with store.snapshot(path) as db:
        expected = json.loads((HERE / "overlap.json").read_text())["tess"]
        roster = db.execute("select visit from roster order by visit").fetchall()
        if (
            store.sha("".join(v for (v,) in roster).encode())
            != expected["watch_set_sha256"]
        ):
            raise ValueError("Audit roster mismatch")
        query = """select m.object_key, m.metadata, m.data, m.checksum from measurements m
            join roster r using(kic) where json_extract(m.metadata,'$.visit')=r.visit
            and json_extract(m.metadata,'$.screen')=r.screen order by m.object_key"""
        seen = 0
        for key, text, blob, checksum in db.execute(query):
            curves, periods = store.decode(text, blob, checksum)
            seen += 1
            yield key, curves, periods, metadata(json.loads(text)), checksum
        if seen != expected["unflagged_target"]:
            raise ValueError("Development store incomplete")


def fitted(row):
    key, curves, periods, inventory, checksum = row
    return row, clocks.compare(curves, periods)


def scheduled(row):
    key, curves, periods, inventory, checksum = row
    return key, dict(checksum=checksum, plan=schedule(curves[0], periods, inventory))


def batches(function, path, workers):
    source = rows(path)
    if workers == 1:
        yield from map(function, source)
        return
    with ProcessPoolExecutor(workers, mp_context=get_context("spawn")) as pool:
        while chunk := list(islice(source, workers * 2)):
            yield from pool.map(function, chunk)


def plan(path, dest, workers):
    assignments = dict(batches(scheduled, path, workers))
    payload = store.encoded(assignments).encode()
    with dest.open("xb") as out:
        out.write(payload)
    print(store.sha(payload), flush=True)


def retrieve(path, source, digest):
    """Read exactly the selected original ZIPs, verify and re-extract in memory."""
    root = path.resolve().parents[2]
    os.environ["FORBIT_HOME"] = str(root)
    sys.path.insert(0, str(HERE.parents[1] / "station"))
    import monitor

    raw = source.read_bytes()
    if store.sha(raw) != digest:
        raise ValueError("Plan changed")
    assignments = json.loads(raw)
    stats = Counter()
    with store.snapshot(path) as db:
        for key, text, blob, checksum in db.execute(
            "select object_key,metadata,data,checksum from measurements order by object_key"
        ):
            item = assignments.pop(key)
            if checksum != item["checksum"]:
                raise ValueError("Changed archive")
            if item["plan"] is None:
                continue
            meta = json.loads(text)
            curves, _ = store.decode(text, blob, checksum)
            doc = store.report(root / "station/watch", meta["visit"])
            sector = item["plan"]["selected"]
            product = doc["inputs"][f"cut{sector:04}"]
            data = store.read_input(root, product)
            quality, photometry = monitor.extract(io.BytesIO(data), doc["info"])
            band = curves[1]
            times, flux, sigma = photometry["target"][:3]
            idx = band[4] == sector
            if quality["sector"] != sector or not all(
                np.array_equal(v[idx], w)
                for v, w in zip(band[1:4], (times, flux - 1, sigma))
            ):
                raise ValueError("Extraction differs from retained measurements")
            stats["verified_visits"] += 1
            stats["original_bytes"] += len(data)
            stats["samples"] += len(times)
    if assignments:
        raise ValueError("Unmatched plans")
    print(
        json.dumps(dict(selected=stats, plan_sha256=digest), sort_keys=True, indent=2)
    )


def replay(path, source, digest, workers):
    raw = source.read_bytes()
    if store.sha(raw) != digest:
        raise ValueError("Plan changed")
    assignments = json.loads(raw)
    counts = Counter()
    stats = {k: Counter() for k in ("first", "selected")}
    suspects = Counter()
    for (key, curves, periods, inventory, checksum), result in batches(
        fitted, path, workers
    ):
        item = assignments.pop(key)
        if item["checksum"] != checksum:
            raise ValueError("Measurements changed")
        counts["objects"] += 1
        # Historical proposals only. A new nomination is not a recovered planet.
        single, joint = result
        a, b = [clocks.prediction(group)[0] for group in (single, joint)]
        counts["single_nominations"] += a is not None
        counts["joint_nominations"] += b is not None
        counts["joint_only"] += b is not None and a is None
        counts["single_only"] += a is not None and b is None
        counts["switch_period"] += (
            a is not None and b is not None and abs(a / b - 1) > 0.001
        )
        suspects.update({reason for fit in joint for reason in fit["alternatives"]})
        decision = item["plan"]
        if decision is None:
            counts["no_visit_requested"] += 1
            continue
        if a is None or a != decision["lead"]["period"]:
            raise ValueError("First instrument result changed")
        counts["planned"] += 1
        counts["changed_visit"] += decision["first"] != decision["selected"]
        t = clocks.prepare(curves[1])
        costs = {v["sector"]: v["bytes"] for v in inventory}
        if costs[decision["selected"]] > costs[decision["first"]]:
            raise ValueError("Budget violation")
        lead, rival = decision["lead"], decision["rival"]
        for arm, totals in stats.items():
            seg = decision[arm]
            which = t.segment == seg
            times = t.t[which]
            w = t.w[which] * (lead["diagnostics"]["K"]["depth"] / 2) ** 2
            # A geometric sensitivity estimate only, never evidence of a dip.
            info = min(leverage(times, w, lead, None), leverage(times, w, lead, rival))
            totals["bytes"] += costs[seg]
            totals["with_informative_samples"] += bool(info > 0)
            totals["nominal_three_sigma"] += bool(2 * info >= 9)
    if assignments:
        raise ValueError("Unmatched plans")
    print(
        json.dumps(
            dict(
                plan_sha256=digest,
                development=dict(counts),
                flags_on_at_least_one_joint_period=dict(suspects),
                retrieval=stats,
            ),
            sort_keys=True,
            indent=2,
        )
    )


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["plan", "retrieve", "replay"])
    parser.add_argument("store", type=Path)
    parser.add_argument("private_plan", type=Path)
    parser.add_argument("--sha256")
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = parser.parse_args()
    if args.mode == "plan":
        plan(args.store, args.private_plan, args.workers)
    elif args.mode == "retrieve":
        retrieve(args.store, args.private_plan, args.sha256)
    else:
        replay(args.store, args.private_plan, args.sha256, args.workers)
