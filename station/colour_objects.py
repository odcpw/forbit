"""Conservative, directly linked source records and exploratory cross-survey contrasts."""

import math
from collections import defaultdict
from itertools import combinations
import numpy as np
import colour_model as model

ORDER = (
    "DESI",
    "target",
    "Pan-STARRS",
    "GALEX",
    "Chandra",
    "LoTSS DR3",
    "VLASS",
    "XMM-Newton",
    "NVSS",
    "eROSITA",
    "ATLAS variables",
)
RADIO = {
    "LoTSS DR3": ("total_flux", "e_total_flux"),
    "NVSS": ("flux_20_cm", "flux_20_cm_error"),
    "VLASS": ("Ftot", "e_Ftot"),
}
XRAY = {
    "Chandra": ("b_flux_ap", None),
    "XMM-Newton": ("ep_flux", "ep_flux_error"),
    "eROSITA": ("b1_flux", "b1_flux_error"),
}


def number(d, k):
    try:
        x = float(d[k])
        if math.isfinite(x):
            return x
    except (KeyError, TypeError, ValueError):
        pass
    return None


def magnitude(d, k):
    value = number(d, k)
    return value if value is not None and 8 < value < 30 else None


def log_flux(name, row):
    d = row["data"]
    f, e = (RADIO | XRAY)[name]
    flux = number(d, f)
    if not flux or flux <= 0:
        return None
    if name == "VLASS" and (number(d, "DupFlag") != 0 or number(d, "QualFlag") != 0):
        return None
    if name == "LoTSS DR3" and (number(d, "majax") or 100) > 15:
        return None
    expected = ("mJy",) if name in RADIO else ("erg/s/cm^2", "erg/cm^2/s")
    if row["units"].get(f) not in expected:
        return None
    if e:
        err = number(d, e)
        if not err or err <= 0 or flux / err < 5:
            return None
        sigma = err / flux / math.log(10)
    else:
        if (number(d, "significance") or 0) < 5:
            return None
        sigma = 0.0  # No error column in this product. Apply a scatter floor below.
    return math.log10(flux), sigma


def contrasts(obj):
    """Metric-specific cohorts. No upper limits, missing bands or epoch differences imputed."""
    rows = obj["members"]
    result = []

    def add(channel, label, value, error=0, unit="mag"):
        result.append(
            dict(
                channel=channel,
                metric=label,
                value=float(value),
                error=float(error),
                unit=unit,
            )
        )

    optical = None
    if "Pan-STARRS" in rows:
        d = rows["Pan-STARRS"]["data"]
        if (number(d, "nDetections") or 0) >= 10:
            mags = {b: magnitude(d, b + "MeanPSFMag") for b in "grizy"}
            for a, b in zip("griz", "rizy"):
                if mags[a] and mags[b]:
                    add("Optical", f"PS1 {a} − {b}", mags[a] - mags[b])
            optical = mags["r"]
    if "GALEX" in rows:
        d = rows["GALEX"]["data"]
        f, n = magnitude(d, "FUVmag"), magnitude(d, "NUVmag")
        if f and n:
            add("Ultraviolet", "GALEX FUV − NUV", f - n)
        if n and optical:
            add("Ultraviolet", "GALEX NUV − PS1 r", n - optical)
    logs = {k: x for k in (*RADIO, *XRAY) if k in rows and (x := log_flux(k, rows[k]))}
    for a, b in combinations(logs, 2):
        channel = "Radio" if b in RADIO else "X-ray" if a in XRAY else "Radio / X-ray"
        add(
            channel,
            f"log {a} / {b}",
            logs[a][0] - logs[b][0],
            math.hypot(logs[a][1], logs[b][1]),
            "dex",
        )
    optical_key = "PS1"
    if obj.get("desi"):
        row = obj["desi"]
        optical = 22.5 - 2.5 * math.log10(row["flux"][1])
        optical_key = "DESI " + row["kind"]
        if "GALEX" in rows and (n := magnitude(rows["GALEX"]["data"], "NUVmag")):
            add("Ultraviolet", "GALEX NUV − " + optical_key + " r", n - optical)
    if optical:
        for name, (log, error) in logs.items():
            # Optical AB flux density in mJy. X-ray energy flux remains in cgs.
            add(
                "Radio / optical" if name in RADIO else "X-ray / optical",
                f"log {name} / {optical_key} r",
                log - (math.log10(3631000) - 0.4 * optical),
                error,
                "dex",
            )
    return result


def assemble(products, pairs, selected):
    # Anchor first, then require all links within the group. Never transitively
    # merge two neighbours through a low-resolution intermediate detection.
    edges = defaultdict(dict)
    rejected = 0
    for g in pairs:
        for p in g["pairs"]:
            if g["capped"] or p["ambiguous"]:
                rejected += 1
                continue
            a = (g["left"], p["a"])
            b = (g["right"], p["b"])
            edges[a][b] = edges[b][a] = p["arcsec"]
    used = set()
    objects = []
    for name in ORDER:
        product = products.get(name, {})
        if product.get("capped"):
            continue
        for i, row in enumerate(product.get("rows", [])):
            anchor = (name, i)
            if anchor in used:
                continue
            group = [anchor]
            for other in sorted(edges[anchor], key=lambda q: (ORDER.index(q[0]), q[1])):
                if other in used or not all(other in edges[v] for v in group):
                    rejected += 1
                    continue
                group.append(other)
            used.update(group)
            members = {}
            for k, j in group:
                block = products[k]
                members[k] = dict(
                    block["rows"][j],
                    index=j,
                    units=block.get("units", {}),
                    arcsec=edges[anchor].get((k, j), 0.0),
                )
            key = name + ":" + row["id"]
            obj = dict(key=key, ra=row["ra"], dec=row["dec"], members=members)
            if name == "DESI" and row["id"] in selected:
                obj["desi"] = selected[row["id"]]
            if "target" in members:
                obj["apertures"] = {
                    k: v for k, v in products.items() if k.startswith("SPHEREx ")
                }
            obj["features"] = contrasts(obj)
            if (
                obj["features"]
                or "desi" in obj
                or len(group) > 1
                or "target" in members
            ):
                objects.append(obj)
    return objects, rejected


def rank(objects, bank):
    """Compare each position with measurements outside its own field."""
    colours = model.Peers(
        [(f["id"], [o["desi"] for o in rows if "desi" in o][:512]) for f, rows in bank]
    )
    values = defaultdict(list)
    origins = defaultdict(set)
    known = set()
    for f, rows in bank:
        for o in rows:
            aliases = {(k, v["id"]) for k, v in o["members"].items()}
            if known & aliases:
                continue
            known.update(aliases)
            for item in o["features"]:
                key = item["metric"]
                values[key].append(item["value"])
                origins[key].add(f["id"])
    ref = {}
    for k, vs in values.items():
        if len(vs) >= 32 and len(origins[k]) >= 3:
            median = float(np.median(vs))
            ref[k] = (
                median,
                float(np.median(abs(np.array(vs) - median))) * 1.4826,
                len(vs),
                len(origins[k]),
            )
    counts = defaultdict(lambda: [0, 0, 0])
    scores = []
    for index, obj in enumerate(objects):
        evidence = []

        def check(channel, detail, evidence=evidence):
            count = counts[channel]
            count[0] += 1
            if detail:
                count[1] += 1
                if detail["score"] >= 4:
                    count[2] += 1
                    evidence.append(detail)

        if "desi" in obj:
            check("DESI colours", model.explanation(obj["desi"], colours))
        for feat in obj["features"]:
            detail = None
            if feat["metric"] in ref:
                med, spread, n, nfields = ref[feat["metric"]]
                scale = max(0.15, spread)
                z = abs(feat["value"] - med) / math.hypot(feat["error"], scale)
                detail = dict(
                    feat, score=z, peers=n, fields=nfields, center=med, spread=scale
                )
            check(feat["channel"], detail)
        if evidence:
            scores.append(
                dict(
                    key=obj["key"],
                    index=index,
                    ra=obj["ra"],
                    dec=obj["dec"],
                    sources=list(obj["members"]),
                    reasons=sorted(evidence, key=lambda v: -v["score"]),
                )
            )
    return sorted(scores, key=lambda s: -s["reasons"][0]["score"]), dict(counts)
