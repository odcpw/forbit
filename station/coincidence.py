"""Kepler ephemeris coincidences. Diagnostics only, never assign a parent or veto a star."""

import json
import math
import sqlite3
import time
import traceback

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

from common import DATA, DB, HERE, RAW, fb, sha, utc, write_json
import survey

# BKJD limits are for this Kepler search only. Do not mix missions or clocks.
FIRST, LAST = 131.0, 1590.0
RATIOS = ((1, 1), (2, 1), (3, 1), (4, 1), (3, 2))


def alignment(a, b):
    """Bound cumulative timing error over the mission, including rational aliases."""
    if a["kic"] == b["kic"]:
        return
    short, long = sorted((a, b), key=lambda r: r["period"])
    p, q = short["period"], long["period"]
    # Half the narrower event, allowing one long cadence for sampling.
    tol = min(0.1 * p, 0.02044 + min(a["hours"], b["hours"]) / 48)
    for m, n in RATIOS:
        if abs(m * p - n * q) > 0.002 * n * q:
            continue
        for branch in range(n):
            start = long["epoch"] + branch * q
            first = math.ceil((FIRST - start) / (q * n))
            last = math.floor((LAST - start) / (q * n))
            if last - first < 2:
                continue
            t = start + first * q * n
            offset = math.remainder(t - short["epoch"], p)
            end = offset + (last - first) * (n * q - m * p)
            worst = max(abs(offset), abs(end))
            if worst <= tol:
                return dict(
                    ratio=f"{m}:{n}",
                    minutes=round(worst * 1440, 1),
                    tolerance=round(tol * 1440, 1),
                    predicted=last - first + 1,
                )


def measured(a, b, tolerance):
    # BKJD is a predicted window center. Count only windows having real data
    # on both stars. Correlated depths may also be caused by shared systematics.
    pairs = []
    right = sorted(
        (v["bkjd"], v["depth_ppm"]) for v in b if v.get("depth_ppm") is not None
    )
    if not right:
        return
    times = np.array([t for t, _ in right])
    used = set()
    for v in a:
        if v.get("depth_ppm") is None:
            continue
        i = int(np.abs(times - v["bkjd"]).argmin())
        if i not in used and abs(times[i] - v["bkjd"]) <= tolerance:
            pairs.append((v["depth_ppm"], right[i][1]))
            used.add(i)
    rho = None
    if len(pairs) >= 8 and min(np.ptp(pairs, axis=0)) > 0:
        rho = round(float(spearmanr(*zip(*pairs)).statistic), 3)
    return dict(
        windows=len(pairs), both_dimmer=sum(x > 0 and y > 0 for x, y in pairs), rho=rho
    )


def signals(c):
    retained = {}
    for (
        k,
        key,
        raw,
        review,
        ra,
        dec,
    ) in c.execute("""select s.kic,s.id,s.doc,r.review,r.ra,r.dec
       from statistics s join records r using(id) where r.source='kepler' order by r.review,s.stamp"""):
        row = json.loads(raw)
        retained[k] = dict(
            kic=k,
            id=key,
            kind="refit",
            review=bool(review),
            ra=ra,
            dec=dec,
            period=row["period"],
            hours=row["hours"],
            epoch=row["epoch"],
        )
    yield from retained.values()
    # Read only peaks with support on both sides of the existing time split.
    for k, key, raw in c.execute("""select kic,id,doc from screens where
      (json_extract(doc,'$.result.training.snr')>=5 and json_extract(doc,'$.result.holdout.snr')>=3)
      or (json_extract(doc,'$.result.extended.training.snr')>=5 and json_extract(doc,'$.result.extended.holdout.snr')>=3)"""):
        doc = json.loads(raw)
        if fb.identity(doc) != key:
            raise ValueError("Kepler screen hash mismatch")
        r = doc["result"]
        for kind, peak in (("screen", r), ("extended", r.get("extended"))):
            if (
                not peak
                or (peak["training"]["snr"] or 0) < 5
                or (peak["holdout"]["snr"] or 0) < 3
            ):
                continue
            if (
                k in retained
                and abs(peak["period"] / retained[k]["period"] - 1) < 0.002
            ):
                continue
            yield dict(
                kic=k,
                id=key,
                kind=kind,
                review=False,
                ra=r["ra"],
                dec=r["dec"],
                period=peak["period"],
                hours=peak["hours"],
                epoch=peak["epoch"],
            )


def season_depths(events):
    """Median quarter means in each four-quarter spacecraft orientation."""
    quarters = {}
    for event in events:
        if event["quarter"] > 0 and event["depth_ppm"] is not None:
            quarters.setdefault(event["quarter"], []).append(event["depth_ppm"])
    depths = {q: np.mean(v) for q, v in quarters.items() if len(v) >= 5}
    result = []
    for index in range(1, 5):
        group = sorted(q for q in depths if (q - index) % 4 == 0)
        if len(group) >= 2:
            result.append(
                dict(
                    quarters=group,
                    ppm=round(float(np.median([depths[q] for q in group]))),
                )
            )
    return result


def reference_tables(c):
    import lab
    import anomalies

    (raw,) = c.execute("select doc from surveys order by stamp desc limit 1").fetchone()
    inputs = json.loads(raw)["inputs"]
    eb = inputs["eb"]
    if sha(RAW / eb["sha256"]) != eb["sha256"]:
        raise ValueError("Damaged binary catalogue")
    # Kirk et al. 2016, table J/AJ/151/68. BJD0 is BJD - 2400000,
    # whereas both the NASA KOI time0bk and our fitted epochs use BKJD.
    catalog = []
    for row in survey.rows(inputs, "eb"):
        if all(row[k].strip() for k in ("Per", "BJD0", "_RA", "_DE")):
            epoch = float(row["BJD0"]) - 54833
            if not -3650 < epoch < 3650:
                continue
            catalog.append(
                dict(
                    kic=str(int(row["KIC"])),
                    label="Eclipsing binary",
                    ra=float(row["_RA"]),
                    dec=float(row["_DE"]),
                    period=float(row["Per"]),
                    epoch=epoch,
                    hours=None,
                )
            )
    if len(catalog) < 2000:
        raise ValueError("Sparse binary catalogue")
    fields = (
        "kepid kepoi_name koi_period koi_time0bk koi_duration koi_disposition ra dec"
    )
    url = survey.tap("select " + fields.replace(" ", ",") + " from cumulative")

    def checked(data):
        rows = anomalies.table(data, fields)
        if len(rows) < 9000:
            raise ValueError("Incomplete KOI table")
        return rows

    refs = []
    try:
        koi = checked(lab.fetch(refs, url, 7 * 86400, validate=checked))
    except (OSError, ValueError) as exc:
        print("KOI comparison unavailable", str(exc)[:180], flush=True)
        koi = []
    for row in koi:
        if all(
            row[k] for k in ("koi_period", "koi_time0bk", "koi_duration", "ra", "dec")
        ):
            catalog.append(
                dict(
                    kic=str(int(row["kepid"])),
                    label=row["kepoi_name"] + " · " + row["koi_disposition"].lower(),
                    ra=float(row["ra"]),
                    dec=float(row["dec"]),
                    period=float(row["koi_period"]),
                    epoch=float(row["koi_time0bk"]),
                    hours=float(row["koi_duration"]),
                )
            )
    return catalog, dict(eb=eb["sha256"], koi=refs[0]["sha256"] if refs else None)


def reference_matches(c, rows):
    catalog, sources = reference_tables(c)
    xyz = survey.vec([(v["ra"], v["dec"]) for v in catalog])
    tree = cKDTree(xyz)
    found = []
    reviewed = 0
    phase_expectation = 0.0
    bins = 256
    for a in rows:
        if not a["review"]:
            continue
        reviewed += 1
        shifted = set()
        origin = survey.vec([(a["ra"], a["dec"])])[0]
        links = []
        for j in tree.query_ball_point(origin, 2 * math.sin(math.radians(0.5))):
            b = catalog[j]
            if not (0 < b["period"] < 2000):
                continue
            # Estimate chance alignment conditional on the observed period and
            # sky position. Count each phase only once across all neighbors.
            p, q = sorted((a["period"], b["period"]))
            if not any(abs(m * p - n * q) <= 0.002 * n * q for m, n in RATIOS):
                continue
            ref = dict(b, hours=b["hours"] or a["hours"])
            for i in range(bins):
                test = dict(a, epoch=a["epoch"] + a["period"] * (i + 0.5) / bins)
                if i not in shifted and alignment(test, ref):
                    shifted.add(i)
            check = alignment(a, ref)
            if check:
                sep = (
                    math.degrees(2 * math.asin(np.linalg.norm(xyz[j] - origin) / 2))
                    * 3600
                )
                links.append(dict(**b, arcsec=round(sep, 1), **check))
        phase_expectation += len(shifted) / bins
        if links:
            events = fb.read(fb.resolve(a["id"]))["result"]["events"]
            found.append(
                dict(
                    target=a,
                    phase_fraction=len(shifted) / bins,
                    neighbors=sorted(links, key=lambda v: v["arcsec"]),
                    seasons=season_depths(events),
                )
            )
    return dict(
        sources=sources,
        targets=found,
        reviewed=reviewed,
        shifts=bins,
        phase_expectation=round(phase_expectation, 2),
    )


def pulse_residuals():
    """Explain long periods with short, smoother cycles, never discard a repeat."""
    from astropy.timeseries import LombScargle
    import screen
    import transit

    store = DATA / "brightening"
    if not (store / "status.json").exists():
        return []
    records = []
    summary = json.loads((store / "status.json").read_bytes())
    for peak in summary["signals"]:
        path = store / (peak["input"] + ".fits")
        if sha(path) != peak["input"]:
            raise ValueError("Brightening input mismatch")
        a = screen.unpack(peak["kic"], path.read_bytes())[0]
        t, flux, error, _, quarter = a
        early = quarter <= transit.PARAMS["last_training_quarter"]
        residual = flux - 1
        base = float(residual[~early] @ residual[~early])
        if base <= 0:
            continue
        modes = []
        # Fixed sequence, no selection by later performance. Reuse the
        # original pulse windows. The later data already helped flag the
        # repeat so this does not constitute another validation sample.
        for _ in range(3):
            if not np.ptp(residual[early]):
                break
            fit = LombScargle(t[early], residual[early], error[early])
            freq, power = fit.autopower(
                minimum_frequency=0.02, maximum_frequency=5, samples_per_peak=10
            )
            w = float(freq[power.argmax()])
            residual = residual - fit.model(t, w)
            later = a[:, ~early].copy()
            later[1] = 1 - residual[~early]
            event = transit.estimate(
                transit.events(later, peak["period"], peak["hours"] / 24, peak["epoch"])
            )
            modes.append(
                dict(
                    days=1 / w,
                    cycles=w * peak["period"],
                    later=event,
                    explained=1 - float(residual[~early] @ residual[~early]) / base,
                )
            )
        records.append(
            dict(
                input=peak["input"],
                kic=peak["kic"],
                period=peak["period"],
                modes=modes,
                version=summary["version"],
                deps=fb.versions(),
            )
        )
    return records


def scan(c):
    rows = list(signals(c))
    matches = []
    if rows:
        lon, lat = np.radians([(r["ra"], r["dec"]) for r in rows]).T
        xyz = np.column_stack(
            [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
        )
        pairs = cKDTree(xyz).query_pairs(
            2 * math.sin(math.radians(0.5)), output_type="ndarray"
        )
        for i, j in pairs:
            a, b = rows[i], rows[j]
            check = alignment(a, b)
            if not check:
                continue
            distance = (
                math.degrees(2 * math.asin(np.linalg.norm(xyz[i] - xyz[j]) / 2)) * 3600
            )
            if a["kind"] == b["kind"] == "refit":
                events = [
                    fb.read(fb.resolve(r["id"]))["result"]["events"] for r in (a, b)
                ]
                check["measured"] = measured(*events, check["tolerance"] / 1440)
            matches.append(dict(a=a, b=b, arcsec=round(distance, 1), **check))
    matches.sort(
        key=lambda pair: (-sum(pair[k]["review"] for k in ("a", "b")), pair["arcsec"])
    )
    keys = sorted({m[k]["kic"] for m in matches for k in ("a", "b") if m[k]["review"]})
    return dict(
        stamp=utc(),
        source=sha(HERE / "coincidence.py"),
        input=fb.identity(rows),
        signals=len(rows),
        hosts=len({r["kic"] for r in rows}),
        review=keys,
        matches=matches,
        catalog=reference_matches(c, rows),
        promoted=False,
    )


if __name__ == "__main__":
    c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=10)
    while True:
        result = scan(c)
        try:
            result["pulses"] = pulse_residuals()
        except Exception:
            traceback.print_exc()
            result["pulse_error"] = True
        write_json(DATA / "coincidence.json", result)
        print(result["hosts"], "hosts", len(result["matches"]), "pairs", flush=True)
        time.sleep(1200)
