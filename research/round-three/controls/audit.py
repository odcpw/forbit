"""Offline development audit of already spent Kepler control outcomes.

No network or station accesses by default. The optional --extract mode reads
a single frozen version and emits only coarse joint histograms. It requires
the original station data directory as the working directory.
"""

import json
import sqlite3
import sys
from collections import Counter, defaultdict
from contextlib import closing
from hashlib import sha256
from math import atan2, cos, floor, hypot, isfinite, log2, pi, radians, sin, sqrt
from pathlib import Path

VERSION = "a0b46f4837adf3c338f74a5b993016e4001264ab665e7ecb86437d53b30ab84f"
UNTIL = "2026-12-15T16:03:24+00:00"
EXPECTED = {"planet": 6862, "binary": 203, "blend": 11, "inverse": 6}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def flag(early, late, trigger):
    """Partition one already measured diagnostic, with no label or truth information."""
    if not isfinite(early) or not isfinite(late):
        raise ValueError("invalid signal-to-noise ratio")
    if early >= trigger and late >= 3:
        return "existing"
    if min(early, late) <= 0:
        return "sign"
    if early + late < trigger + 3:
        return "weak"
    return "both" if min(early, late) >= 3 else "uneven"


def evidence(v):
    def classify(k, f, t):
        early, late = (v[k].get(x) for x in ["early", "late"])
        if not early or not late:
            return "missing"
        return flag(early[f], late[f], t)

    return tuple(
        classify(k, f, threshold)
        for k, f, threshold in [("apertures", "excess_snr", 5), ("secondary", "snr", 6)]
    )


def advisory(v):
    """Research-only flag for additional manual inspection. No change to station records."""
    if v.get("state") != "clear":
        return "preserve existing disposition"
    a, s = evidence(v)
    if {"missing", "existing"} & {a, s}:
        raise ValueError("inconsistent clear status")
    return "inspect imbalance" if "both" in (a, s) else "no additional flag"


def geometry(p):
    """Bracket the projected separation on the entire back half of the injected orbit."""
    e, omega, ci, k = (
        p["ecc"],
        radians(p["omega"]),
        cos(radians(p["inc"])),
        p["radius_ratio"],
    )
    a = 4.2083 * p["period"] ** (2 / 3) * p["mass"] ** (1 / 3) / p["stellar_radius"]
    ell = a * (1 - e * e)
    require(
        0 <= e < 1 and 0 < k < 1 and 0 <= omega <= 2 * pi and 0 <= ci <= 1,
        "invalid orbit",
    )

    def side(theta):
        return ell * hypot(cos(theta), ci * sin(theta)) / (1 + e * cos(theta - omega))

    def overlap(boundary):
        # Lower bound on separation by bounding radius and foreshortening
        # separately over each subinterval. Test witnesses at midpoints.
        stack = [(pi, 2 * pi, 0)]
        unresolved = False
        while stack:
            lo, hi, n = stack.pop()
            mid = (lo + hi) / 2
            if side(mid) < boundary - 1e-9:
                return True
            cosmax = 1 if lo <= omega <= hi else max(cos(lo - omega), cos(hi - omega))
            mincos = 0 if lo <= 1.5 * pi <= hi else min(abs(cos(lo)), abs(cos(hi)))
            lower = (
                ell * sqrt(ci * ci + (1 - ci * ci) * mincos * mincos) / (1 + e * cosmax)
            )
            if lower > boundary + 1e-9:
                continue
            if n == 28:
                unresolved = True
            else:
                stack.extend([(lo, mid, n + 1), (mid, hi, n + 1)])
        return None if unresolved else False

    exterior = overlap(1 + k)
    interior = overlap(1 - k)
    if exterior is None or interior is None:
        return "unresolved"
    require(not interior or exterior, "inconsistent bracket")
    return "full" if interior else "partial" if exterior else "miss"


def phase_check(p, secondary):
    """BATMAN conjunction phases, a diagnostic independent of the exposure profile."""
    if not secondary.get("hours"):
        return "missing"
    w = radians(p["omega"])
    e = p["ecc"]

    def mean(theta):
        f = theta - w
        E = atan2(sqrt(1 - e * e) * sin(f), e + cos(f))
        return (E - e * sin(E)) / (2 * pi)

    predicted = (mean(1.5 * pi) - mean(0.5 * pi)) % 1
    found = secondary["phase"]
    if (
        abs((found - predicted + 0.5) % 1 - 0.5)
        <= secondary["hours"] / 48 / p["period"]
    ):
        return "near"
    return "far"


def extract(db):
    meta = json.loads((Path("versions") / VERSION / "manifest.json").read_bytes())
    require(
        sha256(json.dumps(meta, sort_keys=True, allow_nan=False).encode()).hexdigest()
        == VERSION,
        "revision mismatch",
    )
    hist = Counter()
    seen = set()
    for k, kind, doc in db.execute(
        "select kic,kind,doc from trials where passed=1 and stamp<=?", (UNTIL,)
    ):
        x = json.loads(doc)
        if (
            x.get("version") != VERSION
            or not x["trials"]
            or x["params"].get("skipped") is not None
        ):
            continue
        if (x.get("cpu") or {}).get("status") != "Needs review":
            continue
        v = x["vetting"]
        require(
            v["source"] == meta["vetting"]
            and str(x["star"]["kic"]) == str(k)
            and x["kind"] == kind,
            "wrong source",
        )
        p = x["params"]
        period = x["cpu"]["period"]
        if kind != "inverse" and (
            not p.get("period") or abs(period / p["period"] - 1) >= 0.0002
        ):
            continue
        require(k not in seen and kind in EXPECTED, "duplicate or unknown host")
        seen.add(k)
        state = v["state"]
        geom = phase = "-"
        if kind in ("binary", "blend"):
            geom = geometry(p)
            phase = phase_check(p, v.get("secondary", {}))
        a = s = advice = depth = period_bin = radius = "-"
        if state != "incomplete":
            a, s = evidence(v)
            require(
                (state == "flagged") == ("existing" in (a, s)),
                "wrong historical outcome",
            )
        if state == "clear":
            advice = advisory(v)
            # Coarse strata defined only by measured CPU period and early PSF depth.
            d = v["apertures"]["early"]["psf_ppm"]
            depth = (
                "nonpositive" if d <= 0 else str(max(-4, min(5, floor(log2(d / 1000)))))
            )
            period_bin = str(max(-1, min(4, floor(log2(period)))))
            if kind == "binary":
                size = p["stellar_radius"] * p["radius_ratio"] / 0.0091577
                radius = (
                    "assumed"
                    if p["assumed"]
                    else ("over" if size > 6 else "inside" if size >= 1 else "under")
                )
        hist[(kind, state, geom, phase, a, s, advice, depth, period_bin, radius)] += 1
    return {
        "version": VERSION,
        "through": UNTIL,
        "script": meta["script"],
        "vetting": meta["vetting"],
        "profile": meta["batman"],
        "columns": [
            "count",
            "kind",
            "state",
            "secondary_shape",
            "phase",
            "aperture",
            "secondary",
            "advice",
            "depth_bin",
            "period_bin",
            "binary_radius_support",
        ],
        "rows": [[n, *r] for r, n in sorted(hist.items())],
    }


def summarize(doc):
    require(
        doc["version"] == VERSION and doc["through"] == UNTIL, "unexpected revision"
    )
    geom = defaultdict(Counter)
    by_kind = defaultdict(Counter)
    grouped = defaultdict(Counter)
    for n, k, state, g, phase, a, s, advice, depth, period, radius in doc["rows"]:
        require(
            n > 0 and k in EXPECTED and state in ("clear", "flagged", "incomplete"),
            "invalid row",
        )
        if k in ("binary", "blend"):
            geom[k + "_" + state][g] += n
        if state != "clear":
            continue
        require(
            advice
            == ("inspect imbalance" if "both" in (a, s) else "no additional flag"),
            "guard mismatch",
        )
        z = by_kind[k]
        z["n"] += n
        if k == "binary":
            z["radius_" + radius] += n
            z["miss_radius_" + radius] += n * (g == "miss")
        z["positive_excess_twice"] += n * (a != "sign")
        z["positive_secondary_twice"] += n * (s != "sign")
        z["aperture_total"] += n * (a in ("both", "uneven"))
        z["secondary_total"] += n * (s in ("both", "uneven"))
        z["either_total"] += n * bool({"both", "uneven"} & {a, s})
        z["aperture_advisory"] += n * (a == "both")
        z["secondary_advisory"] += n * (s == "both")
        z["inspect"] += n * (advice == "inspect imbalance")
        if g != "-":
            z["crosses"] += n * (g in ("full", "partial"))
            z["phase_near_given_crossing"] += n * (
                g in ("full", "partial") and phase == "near"
            )
            z["inspect_given_miss"] += n * (
                g == "miss" and advice == "inspect imbalance"
            )
            z["secondary_advice_given_miss"] += n * (g == "miss" and s == "both")
        cell = grouped[(k, period, depth)]
        cell["n"] += n
        cell["inspect"] += n * (advice == "inspect imbalance")
    require({k: v["n"] for k, v in by_kind.items()} == EXPECTED, "different cohort")
    matches = defaultdict(Counter)
    for (k, p, d), cell in grouped.items():
        if k == "planet":
            continue
        z = matches[k]
        ref = grouped.get(("planet", p, d))
        if ref is None:
            z["unmatched"] += cell["n"]
            continue
        z["shared_cells"] += 1
        z["matched"] += cell["n"]
        z["matched_inspect"] += cell["inspect"]
        z["planet_hosts"] += ref["n"]
        z["planet_inspect"] += ref["inspect"]
    return {"geometry": geom, "clear_by_kind": by_kind, "common_support": matches}


if __name__ == "__main__":
    if sys.argv[1:] == ["--extract"]:
        with closing(
            sqlite3.connect("file:index.db?mode=ro", uri=True, timeout=3)
        ) as db:
            db.execute("pragma query_only=on")
            db.execute("begin")
            result = extract(db)
            summarize(result)
        print(json.dumps(result, allow_nan=False, sort_keys=True))
    elif not sys.argv[1:]:
        result = summarize(
            json.loads(Path(__file__).with_name("histogram.json").read_bytes())
        )
        print(json.dumps(result, sort_keys=True, indent=2))
    else:
        raise SystemExit("Expected no arguments or --extract")
