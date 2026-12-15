"""Timing and design geometry only. Never fit real velocities or event images."""

import argparse
import csv
import hashlib
import io
import json
import math
import os
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
from astropy.coordinates import SkyCoord

FIVE = Path(__file__).resolve().parents[2] / "round-five"
FIELDS = (
    "tic_id,gaia_dr3_id,ra,dec,pl_name,default_flag,pl_orbper,pl_orbpererr1,pl_orbpererr2,"
    "pl_orbperlim,pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_tranmidlim,pl_tsystemref,pl_trandur,pl_refname"
)
QUERY = f"select {FIELDS} from ps where tran_flag=1 and pl_tranmid is not null and pl_orbper is not null"
CLOCK = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
    {"query": QUERY, "format": "csv"}
)
MID = "https://osf.io/download/fd54n/"
MID_SHA = "533449b7a9bede2541d78c6a2697913762ad30262bce319c79d87f02f538348c"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def obtain(path, url, fetch):
    if fetch and not path.exists():
        with urlopen(url, timeout=90) as response:
            b = response.read(20_000_001)
            if (
                len(b) > 20_000_000
                or not b
                or len(b) != int(response.headers.get("Content-Length", len(b)))
            ):
                raise ValueError("unexpected size")
            if url == MID and sha(b) != MID_SHA:
                raise ValueError("changed ExoClock release")
            if url == CLOCK and not b.startswith(FIELDS.encode()):
                raise ValueError("archive schema")
            with path.open("xb") as f:
                f.write(b)
    return path.read_bytes()


def sky(pairs):
    a, d = np.asarray(pairs, dtype=float).T
    if not (np.all((a >= 0) & (a < 360)) and np.all(abs(d) <= 90)):
        raise ValueError("invalid coordinates")
    return SkyCoord(a, d, unit="deg")


def sample(q):
    # Independent spherical replay of the round-five masks from pinned metadata.
    previous = read(FIVE / "summary.json")
    for key, expected in previous["ledger_sha256"].items():
        if sha((q / key).read_bytes()) != expected:
            raise ValueError("unrecognized round-five snapshot")
    info = read(q / "history.json")
    spent = sky(
        info["current"]
        + info["previous"]
        + info["reserved"]
        + read(q / "physical/exclusions.json")
        + [
            [r["ra"], r["dec"]]
            for r in read(q / "transit/inventory.json")["rows"]
            if r["status"] == "eligible"
        ]
    )
    reserved = set(info["ids"])
    roster = read(q / "physical/roster.json")
    if roster["previous_sha"] != sha((q / "physical/exclusions.json").read_bytes()):
        raise ValueError("history exclusions changed")
    scenes = roster["scenes"]

    def pos(rows):
        return sky([(r["ra"], r["dec"]) for r in rows])

    def usable(rows):
        near = pos(rows).match_to_catalog_sky(spent)[1].arcsec
        return {
            i
            for i, r in enumerate(rows)
            if r["tic"] not in reserved
            and near[i] > 360
            and not (260 < r["ra"] < 325 and 25 < r["dec"] < 65)
        }

    eligible = usable(scenes)
    hosts = {
        r["tic"]: r
        for i, r in enumerate(scenes)
        if i in eligible and r["role"] == "planet"
    }
    inv = read(q / "blends/inventory.json")
    raw = (q / "blends/selection.json").read_bytes()
    if sha(raw) != inv["selection_sha256"]:
        raise ValueError("image selection")
    images = []
    for v, r in zip(json.loads(raw)["ids"], inv["rows"], strict=True):
        if v["file"] != r["file"]:
            raise ValueError("event order")
        if r["status"] == "multi_sector":
            images.append({**v, "tic": v["host"], "ra": r["ra"], "dec": r["dec"]})
    loc = pos(images)
    match, sep, _ = loc.match_to_catalog_sky(pos(scenes))
    field = []
    linked = {}
    independent = {}
    for j in sorted(usable(images)):
        e = images[j]
        if sep[j].arcsec <= 360:
            if (
                sep[j].arcsec <= 3
                and e["tic"] in hosts
                and scenes[match[j]]["tic"] == e["tic"]
            ):
                linked[e["tic"]] = e
            continue
        if field and np.min(loc[j].separation(loc[field]).arcsec) <= 360:
            continue
        field.append(j)
        independent[e["tic"]] = e
    check = previous["events"]
    if (
        len(hosts) != previous["velocities"]["planet"]["remaining"]
        or Counter(v["group"] for v in linked.values())
        != check["same_tic_within_three_arcsec_already_in_velocity_sample"]
        or Counter(v["group"] for v in independent.values()) != check["remaining"]
    ):
        raise ValueError("previous exclusions differ")
    return (
        hosts,
        linked,
        {k: r for k, r in independent.items() if r["group"] == "planet"},
    )


def references(data):
    table = csv.DictReader(io.StringIO(data.decode()))
    if table.fieldnames != FIELDS.split(","):
        raise ValueError("clock schema")
    names = {}
    models = defaultdict(lambda: defaultdict(list))
    for v in table:
        if None in v or not v["pl_name"] or v["pl_refname"] is None:
            raise ValueError("incomplete planetary reference")
        key = v["pl_name"].replace(" ", "")
        ident = (v["pl_name"], v["tic_id"])
        if names.setdefault(key, ident) != ident:
            raise ValueError("ambiguous cross-archive planet name")
        if (
            v["pl_tsystemref"] != "BJD-TDB"
            or v["pl_tranmidlim"] != "0"
            or v["pl_orbperlim"] != "0"
            or not v["tic_id"].startswith("TIC ")
            or not v["gaia_dr3_id"]
            or not v["pl_refname"]
        ):
            continue
        try:
            period, t0, *errs = [
                float(v[k])
                for k in (
                    "pl_orbper",
                    "pl_tranmid",
                    "pl_orbpererr1",
                    "pl_orbpererr2",
                    "pl_tranmiderr1",
                    "pl_tranmiderr2",
                )
            ]
        except ValueError:
            continue
        if not (
            np.isfinite([period, t0, *errs]).all()
            and 2450000 < t0 < 2500000
            and period > 0
            and all(abs(x) > 0 for x in errs)
        ):
            continue
        dp, dt = 3 * max(map(abs, errs[:2])), 3 * max(map(abs, errs[2:]))
        if dp >= period:
            continue
        models[v["tic_id"][4:]][v["pl_name"]].append(
            ((period, t0, dp, dt), v["gaia_dr3_id"], (float(v["ra"]), float(v["dec"])))
        )
    return models


def observations(data):
    if sha(data) != MID_SHA:
        raise ValueError("ExoClock digest")
    rows = csv.reader(io.StringIO(data.decode()), delimiter="\t")
    if [x.strip() for x in next(rows)] != [
        "Planet",
        "Tmid (BJD_TDB)",
        "Tmid unc.",
        "source",
        "ID",
    ]:
        raise ValueError("midtime format")
    ground = []
    # The release separates name and time with whitespace despite a tabbed header.
    for pair, unc, source, uid in rows:
        if source.strip() != "exoclock":
            continue
        name, mid = pair.split()
        ground.append((name, float(mid), float(unc), uid.strip()))
    multiplicity = Counter(uid for _, _, _, uid in ground)
    out = defaultdict(list)
    for name, t, s, uid in ground:
        if (
            not uid
            or multiplicity[uid] != 1
            or not (2450000 < t < 2500000 and 0 < s < 1)
        ):
            continue
        out[name].append((t, s))
    return out


def dates(q):
    base = q / "physical"
    data = (base / "tks.tsv").read_bytes()
    if sha(data) != read(base / "receipts.json")["tks.tsv"]["sha256"]:
        raise ValueError("changed velocity file")
    table = data.decode().split("#Name: J/ApJS/272/32/tksxxrvs\n")[1]
    it = iter(table.splitlines())
    cols = next(x.split("\t") for x in it if x.startswith("recno\t"))
    next(it)
    next(it)
    out = {}
    for x in it:
        if not x.strip() or x.startswith("#"):
            break
        fields = x.split("\t")
        n, k, i, t = (
            fields[cols.index(c)].strip() for c in ("recno", "TKS", "Inst", "BJD")
        )
        if not (2450000 < float(t) < 2500000 and i in ("HIRES", "APF")):
            raise ValueError("velocity timestamp")
        out[int(n)] = (k, i, float(t))
    if len(out) != 9204:
        raise ValueError("TKS row count")
    return out


def matches(e, c):
    p, t, dp, dt = c
    # The TCE clock is a fixed catalogue lookup, with no formal measurement error here.
    trial = e["epoch"] + 2457000.0
    n = round((trial - t) / p)
    return abs(p - e["period"]) + dp <= 2e-4 * e["period"] and abs(
        trial - t - n * p
    ) + dt + abs(n) * dp <= 0.02 * (p - dp)


def ground_check(clocks, obs):
    if not clocks or not obs:
        return False
    for p, t, dp, dt in clocks:
        ids = set()
        for mid, sigma in obs:
            n = round((mid - t) / p)
            if abs(mid - t - n * p) + dt + abs(n) * dp + 3 * sigma > 0.02 * (p - dp):
                return False
            ids.add(n)
        if len(ids) < 2:
            return False
    return True


def leverage(visits, c):
    """Lower bound on smallest singular value of both quadratures after detrending."""
    p, _, dp, _ = c
    # One actual time per integer BJD, avoiding artificially dense intra-day sampling.
    if not np.isfinite(c).all() or not 0 <= dp < p or not np.isfinite(visits).all():
        raise ValueError("invalid phase geometry")
    t = np.unique(visits)
    t = t[np.unique(np.floor(t), return_index=True)[1]]
    if len(t) < 8:
        return False
    t = t - (t.max() + t.min()) / 2
    angle = 2 * np.pi * t / p
    X = np.column_stack((np.sin(angle), np.cos(angle)))
    # The epoch rotates the two columns and cannot change their singular values.
    # An additional two minutes per time is a stress assumption, not a time conversion.
    bound = 2 * np.pi * (np.abs(t) * dp / p + 2 / 1440) / (p - dp)
    for j in range(-1, len(t)):
        keep = np.arange(len(t)) != j
        z = t[keep]
        if np.ptp(z) < p + dp:
            return False
        trend = np.column_stack((np.ones(len(z)), z))
        q = np.linalg.qr(trend)[0]
        x = X[keep]
        s = np.linalg.svd(x - q @ (q.T @ x), compute_uv=False)[-1]
        if s - np.linalg.norm(bound[keep]) < math.sqrt(len(z) / 8):
            return False
    return True


def main(q, root, fetch):
    hosts, linked, other = sample(q)
    os.umask(0o077)
    if root.resolve().is_relative_to(FIVE.parents[1]):
        raise ValueError("keep private inputs outside git")
    if fetch:
        root.mkdir(parents=True, exist_ok=True)
    clock = obtain(root / "clocks.csv", CLOCK, fetch)
    ground = observations(obtain(root / "midtimes.txt", MID, fetch))
    model = references(clock)
    times = dates(q)
    coverage = {}
    for lane, group in [
        ("velocities", hosts),
        ("linked_subset", linked),
        ("additional_images", other),
    ]:
        count = Counter(hosts=len(group))
        for tic, r in group.items():
            scene = hosts.get(tic)
            event = None if lane == "velocities" else r
            coord = sky([(r["ra"], r["dec"])])[0]
            qualified = []
            for name, rows in model[tic].items():
                if len({v[1] for v in rows}) != 1:
                    continue
                if coord.separation(sky([v[2] for v in rows])).arcsec.max() > 3:
                    continue
                if scene and {a[2] for a in scene["ephemerides"]} != {rows[0][1]}:
                    continue
                qualified.append((name, [v[0] for v in rows]))
            if not qualified:
                continue
            count["explicit_clock_hosts"] += 1
            if event:
                qualified = [
                    (n, cs) for n, cs in qualified if all(matches(event, c) for c in cs)
                ]
                if len(qualified) != 1:
                    continue
                count["unique_event_match"] += 1
            if scene:
                inst = defaultdict(list)
                for n in scene["rv_rows"]:
                    source, i, t = times[n]
                    if source != scene["source"]:
                        raise ValueError("velocity identity")
                    inst[i].append(t)
            any_clock = False
            leverage_any = False
            timing_any = False
            both = False
            for name, cs in qualified:
                obs = ground.get(name.replace(" ", ""), [])
                any_clock |= bool(obs)
                timing = ground_check(cs, obs)
                geometry = bool(scene) and any(
                    all(leverage(timeset, c) for c in cs) for timeset in inst.values()
                )
                timing_any |= timing
                leverage_any |= geometry
                both |= timing and geometry
            count["ground_records_available"] += int(any_clock)
            count["ground_two_cycles"] += int(timing_any)
            if scene:
                count["phase_support"] += int(leverage_any)
                count["ground_and_phase_same_planet"] += int(both)
        coverage[lane] = dict(count)
    return {
        "coverage": coverage,
        "clocks_sha256": sha(clock),
        "ground_sha256": MID_SHA,
        "adjudicated": 0,
        "production_eligible": False,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reserve", type=Path, required=True)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    print(
        json.dumps(main(args.reserve, args.root, args.fetch), indent=2, sort_keys=True)
    )
