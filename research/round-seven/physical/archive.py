"""Offline data bridge. Fit only ground transit times on public development controls."""

import argparse
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord

HERE = Path(__file__).resolve().parent
SIX = HERE.parents[1] / "round-six"
sys.path[:0] = [str(HERE), str(SIX / "physical")]
import bridge
from bridge import read, sha
from development import simulate
from joint import CLASSES, posterior, require


def check_clocks(path):
    raw = (path / "physical/clocks.csv").read_bytes()
    require(sha(raw) == read(SIX / "physical/summary.json")["clocks_sha256"])
    return bridge.references(raw), bridge.observations(
        (path / "physical/midtimes.txt").read_bytes()
    )


def schedule(prior, refs, ground):
    # Round six has already examined the timing and plate metadata here.
    hosts, linked, _ = bridge.sample(prior)
    anchors = read(prior / "physical/pilot/anchors.json")
    exposures = {r["source"]: r for r in read(prior / "physical/pilot/exposures.json")}
    dates = bridge.dates(prior)
    options = []
    for tic, e in linked.items():
        target = hosts[tic]
        src = target["source"]
        if not anchors.get(src, {}).get("unique_expected") or not exposures[src].get(
            "rotation_and_window"
        ):
            continue
        inst = defaultdict(list)
        for n in target["rv_rows"]:
            key, i, t = dates[n]
            require(key == src)
            inst[i].append(t)
        for name, rows in refs[tic].items():
            clocks = [r[0] for r in rows]
            if not (
                all(bridge.matches(e, c) for c in clocks)
                and {r[1] for r in rows} == {a[2] for a in target["ephemerides"]}
                and bridge.sky([r[2] for r in rows])
                .separation(bridge.sky([(e["ra"], e["dec"])]))
                .arcsec.max()
                <= 3
            ):
                continue
            obs = ground.get(name.replace(" ", ""), [])
            if not bridge.ground_check(clocks, obs):
                continue
            p, t, _, _ = min(clocks, key=lambda v: (v[2], v[3]))
            cycles = np.unique([round((mid - t) / p) for mid, _ in obs])
            rv = []
            for values in inst.values():
                v = np.unique(values)
                v = v[np.unique(np.floor(v), return_index=True)[1]]
                if len(v) >= 3:
                    rv.append(v)
            if not any(all(bridge.leverage(x, c) for c in clocks) for x in rv):
                continue
            angles = np.radians(
                [i["orientation_deg"] for i in exposures[src]["images"]]
            )
            # A WCS column gives the sky angle of the detector axis. Only
            # relative orientation is borrowed, all source positions are fictitious.
            options.append((p, t, rv, angles[0] - angles, cycles))
    require(len(options) == 1)
    return options[0]


def pilot(observing):
    result = {}
    for i, family in enumerate(CLASSES):
        data, _ = simulate(707 + i, family, schedule=observing)
        out = posterior(data)
        result[family] = {
            "leading_family": out["family"],
            "ratio": out["period_factor"],
            "holds": out["holds"],
        }
    return {"schedules": 1, "synthetic_only": result}


def controls(prior, six, history, refs, ground):
    six_expected = read(SIX / "transit/lock.json")["admission"]
    require(
        sha((six / "transit/inventory.json").read_bytes())
        == six_expected["inventory_sha256"]
    )
    require(sha((six / "history.json").read_bytes()) == six_expected["history_sha256"])
    avoid = read(prior / "physical/exclusions.json")
    blocked = {item["host"] for item in read(prior / "blends/selection.json")["ids"]}
    for path in (prior / "history.json", six / "history.json", history):
        h = read(path)
        require(h["ids"] and h["reserved"] and h["previous"] and h["current"])
        blocked.update(h["ids"])
        avoid.extend(h["reserved"] + h["previous"] + h["current"])
    for path in (
        prior / "transit/inventory.json",
        six / "transit/inventory.json",
        prior / "physical/roster.json",
        prior / "blends/inventory.json",
    ):
        records = read(path)
        for row in records.get("scenes", records.get("rows", [])):
            if "ra" in row:
                avoid.append([row["ra"], row["dec"]])
            if row.get("tic"):
                blocked.add(row["tic"])
    avoid.extend(r["center"] for r in read(prior / "motion/inventory.json")["blocks"])
    avoid.extend(r[:2] for r in read(prior / "motion/history.json")["used"])
    used = bridge.sky(avoid)
    candidates = []
    for tic, models in refs.items():
        if tic in blocked:
            continue
        for name, rows in models.items():
            records = sorted(ground.get(name.replace(" ", ""), []))
            if len(records) < 12 or len({x[1] for x in rows}) != 1:
                continue
            ra, dec = rows[0][2]
            if 260 < ra < 325 and 25 < dec < 65:
                continue
            pos = SkyCoord(ra, dec, unit="deg")
            if (
                abs(pos.barycentrictrueecliptic.lat.deg) <= 35
                or pos.match_to_catalog_sky(used)[1].arcsec.item() <= 360
                or pos.separation(bridge.sky([x[2] for x in rows])).arcsec.max() > 3
            ):
                continue
            # Only a coarse public period for initial integer cycle assignments.
            approx = round(float(np.median([r[0][0] for r in rows])), 4)
            if approx < 1.0:
                continue
            events = {}
            for mid, error in records:
                count = round((mid - records[0][0]) / approx)
                events.setdefault(count, (mid, error))
            if len(events) >= 12:
                candidates.append((len(events), name, tic, ra, dec, approx, events))
    chosen = []
    for row in sorted(candidates, key=lambda r: (-r[0], r[1])):
        pos = SkyCoord(row[3], row[4], unit="deg")
        if any(
            x[2] == row[2]
            or pos.separation(SkyCoord(x[3], x[4], unit="deg")).arcsec <= 360
            for x in chosen
        ):
            continue
        chosen.append(row)
        if len(chosen) == 6:
            break
    require(len(chosen) == 6)
    return chosen


def forecast(chosen):
    # Predict later observed transit epochs using only the first two thirds
    # of each series. A missing date does not rule out a shorter period.
    offsets = []
    pull = []
    fit_count = 0
    doubled = []
    half = []
    for count, _, _, _, _, approx, events in chosen:
        split = 2 * count // 3
        n = np.array(sorted(events), float)
        times, errors = np.array([events[i] for i in n]).T
        t = times - times[0]
        s = np.hypot(errors, 1 / 1440)
        X = np.column_stack((np.ones(split), n[:split])) / s[:split, None]
        y = t[:split] / s[:split]
        epoch, period = np.linalg.lstsq(X, y, rcond=None)[0]
        require(abs(period - approx) < 0.001 * approx)
        covariance = np.linalg.inv(X.T @ X)
        fit_count += split

        def distance(scale, t=t, split=split, epoch=epoch, period=period):
            a = (t[split:] - epoch) / (period * scale)
            return (a - np.rint(a)) * period * scale

        resid = distance(1.0)
        offsets.extend(abs(resid))
        doubled.extend(abs(distance(2.0)))
        half.extend(abs(distance(0.5)))
        design = np.column_stack(
            (np.ones(len(resid)), np.rint((t[split:] - epoch) / period))
        )
        sigma = np.sqrt(s[split:] ** 2 + np.sum(design @ covariance * design, axis=1))
        pull.extend(abs(resid) / sigma)
    minutes = np.array(offsets) * 1440
    return {
        "known_hosts": len(chosen),
        "early_cycles": fit_count,
        "later_cycles": len(offsets),
        "later_within_10_min": int(np.sum(minutes <= 10)),
        "half_period_within_10_min": int(np.sum(np.array(half) * 1440 <= 10)),
        "double_period_within_10_min": int(np.sum(np.array(doubled) * 1440 <= 10)),
        "later_within_3_formal_errors": int(np.sum(np.array(pull) <= 3)),
        "median_abs_minutes": round(float(np.median(minutes)), 3),
        "p90_abs_minutes": round(float(np.quantile(minutes, 0.9)), 3),
    }


def main(prior, six, root, freeze):
    os.umask(0o077)
    require(not root.resolve().is_relative_to(HERE.parents[2]))
    refs, ground = check_clocks(six)
    subset = schedule(prior, refs, ground)
    h = root.parent / "history.json"
    chosen = controls(prior, six, h, refs, ground)
    record = root / "spent.json"
    positions = [[r[3], r[4]] for r in chosen]
    if freeze:
        with record.open("x") as f:
            json.dump(positions, f, allow_nan=False)
    require(read(record) == positions)
    return {
        "history": sha(h.read_bytes()),
        "ground_controls": forecast(chosen),
        "borrowed_schedule": pilot(subset),
        "adjudicated": 0,
        "production_eligible": False,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reserve5", type=Path)
    p.add_argument("reserve6", type=Path)
    p.add_argument("root", type=Path)
    p.add_argument("--freeze", action="store_true")
    a = p.parse_args()
    print(
        json.dumps(
            main(a.reserve5, a.reserve6, a.root, a.freeze), indent=2, sort_keys=True
        )
    )
