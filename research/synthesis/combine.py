"""Paired synthesis of comparable experiments. Run offline after each public recount."""

import json
from collections import Counter
from hashlib import sha256
from math import fsum, sqrt
from pathlib import Path
from statistics import median

from scipy.stats import beta, t

ROOT = Path(__file__).resolve().parent.parent
STUDIES = ("lattice", "rivals", "uncertainty", "detuning", "geometry")
THREE = ("short", "parity", "background")
SIX = (*THREE, "ephemeris", "coverage", "physical")


def read(path):
    return json.loads(path.read_bytes())


def interval(n, wins, losses):
    """Simultaneous tail inversion for two mutually exclusive changes."""

    def upper(x):
        if x == n:
            return 1.0
        return float(max((x + 1) / n, beta.ppf(1 - 0.05 / 4, x + 1, n - x)))

    return [1 - upper(n - wins) - upper(losses), upper(wins) + upper(n - losses) - 1]


def contrast(a, b):
    return {
        "n": 1,
        "baseline": int(a),
        "candidate": int(b),
        "wins": int(b and not a),
        "losses": int(a and not b),
    }


def effect(record):
    n, w, l = (record[k] for k in ("n", "wins", "losses"))
    if record["candidate"] - record["baseline"] != w - l or w + l > n:
        raise ValueError("inconsistent paired counts")
    return dict(record, difference=(w - l) / n, interval=interval(n, w, l))


def random_effects(studies):
    """Sensitivity only. Paired sampling variances and modified Knapp–Hartung."""

    def estimate(weights, values):
        return fsum(w * y for w, y in zip(weights, values, strict=True)) / fsum(weights)

    k = len(studies)
    y = [r["difference"] for r in studies]
    v = [
        ((r["wins"] + r["losses"]) / r["n"] - d * d) / (r["n"] - 1)
        for r, d in zip(studies, y, strict=True)
    ]
    if k < 3 or min(v) <= 0:
        raise ValueError("insufficient variation for random effects")
    weights = [1 / x for x in v]
    mean = estimate(weights, y)
    q = fsum(w * (d - mean) ** 2 for w, d in zip(weights, y, strict=True))
    tau2 = max(0, (q - k + 1) / (fsum(weights) - estimate(weights, weights)))
    wr = [1 / (x + tau2) for x in v]
    center = estimate(wr, y)
    scale = fsum(w * (d - center) ** 2 for w, d in zip(wr, y, strict=True)) / (k - 1)
    half = float(t.ppf(0.975, k - 1)) * sqrt(max(1, scale) / fsum(wr))
    return {
        "k": k,
        "estimate": center,
        "interval": [center - half, center + half],
        "tau": sqrt(tau2),
        "q": q,
        "multiplier": max(1, scale),
    }


def calls(track, m=1, guards=()):
    if "pick" not in track:
        return False
    result = track["checks"][str(track["pick"][m])]
    if "margin" not in result:
        return False
    return not any(track["rivals"][name]["hold"] for name in guards)


def hit(row, arm, m, guards):
    track = row["arms"][arm]
    if not calls(track, m, guards):
        return False
    j = track["pick"][m]
    chk = track["checks"][str(j)]
    return j in track["clock"] and chk["n"] == row["n"] and chk["short"]


BANDS = ((2, 4), (5, 15), (16, 32), (33, 64))


def band(row):
    lo, hi = next((x, y) for x, y in BANDS if x <= row["n"] <= y)
    return f"band/{lo}-{hi}"


def first_loss(row, m):
    """First unmet requirement, with post-selection holds excluded."""
    track = row["arms"]["faint"]
    if "pick" not in track:
        return "unmeasured"
    limit = 6 if m == 0 else 7
    if not any(j < limit for j in track["period"]):
        return "period"
    if not any(j < limit for j in track["clock"]):
        return "phase"
    j = track["pick"][m]
    if j not in track["clock"]:
        return "selection"
    if track["checks"][str(j)]["flags"]:
        return "station"
    return "recovered" if hit(row, "faint", m, ()) else "short_or_extra"


def breakdown(rows):
    result = {}
    for m, label in enumerate(("six", "expanded")):
        counts = Counter()
        for row in rows:
            reason = first_loss(row, m)
            counts[reason] += 1
            counts[band(row) + "/" + reason] += 1
        result[label] = dict(counts)
    return result


def profile_table(records, report):
    """Describe one test only. The supplied diagnostic bypasses selection."""
    stages = Counter()
    choices = Counter()
    supplied = Counter()
    information = {
        key: [] for key in ("early", "late", "early_separate", "late_separate")
    }
    for row in records:
        if not row.get("group", "").startswith("shoulder/"):
            continue
        t = row["track"]
        if "pick" not in t:
            stages["unmeasured"] += 1
            continue
        record = t["rivals"]["geometry"]
        fit = record["fit"]
        annotation = t["match"][str(t["pick"][1])]
        aligned = annotation["geometry"]["aligned"]
        good = aligned and fit["flag"]
        supplied[
            "both"
            if good and annotation["supplied"]["resolved"]
            else "new_only"
            if good
            else "supplied_only"
            if annotation["supplied"]["resolved"]
            else "neither"
        ] += 1
        if fit["rank"] is None:
            stages["no_nomination"] += 1
        elif not aligned:
            stages["misaligned_flag" if fit["flag"] else "misaligned_withheld"] += 1
        elif not fit["covered"]:
            stages["incomplete_late_fit"] += 1
        elif not fit["flag"]:
            stages["late_rejection"] += 1
        else:
            stages["correct"] += 1
            for key, values in information.items():
                values.append(fit[key]["info"])
            winner = max(
                (r for r in record["candidates"] if r[2] is not None),
                key=lambda r: r[2],
            )
            j, scale, rank = winner
            if rank != fit["rank"]:
                raise ValueError("different early selection")
            choices[
                ("six" if j < 6 else "seventh")
                + "/"
                + {1: "direct", 0.5: "halved", 2: "doubled"}[scale]
            ] += 1
    if sum(stages.values()) != 384 or stages["correct"] != report["paired"]["correct"]:
        raise ValueError("incomplete shape comparison")
    return {
        "stages": dict(stages),
        "aligned_sources": dict(choices),
        "supplied_comparison_measured": dict(supplied),
        "median_information_on_correct": {
            k: median(v) if v else None for k, v in information.items()
        },
    }


def panel(name):
    directory = ROOT / "roadmap" / name
    source = directory / "votes.jsonl"
    digest = sha256(source.read_bytes()).hexdigest()
    join = read(directory / "join.json")
    if (
        digest != join["votes"]
        or sha256((directory / "seal.json").read_bytes()).hexdigest() != join["seal"]
    ):
        raise ValueError("study record changed")
    records = [json.loads(line) for line in source.read_text().splitlines()]
    rows = [r for r in records if "arms" in r]
    report = read(directory / "report.json")
    detail = {}
    if name == "geometry":
        detail["profile"] = profile_table(records, report)
        report = report["legacy"]
    if name in ("geometry", "detuning"):
        report = report["previous"]
    if len(rows) != 384 or report["paired"]["N"] != len(rows):
        raise ValueError("host count")
    stressed = [{} for _ in rows]
    for r in records:
        arm, sep, idx = r.get("group", "").partition("/")
        if sep and arm in ("overlap", "alternating", "wave"):
            stressed[int(idx)][arm] = r["track"]
    methods = {"six": (0, ()), "expanded": (1, ())}
    if name != "lattice":
        methods["three"] = 1, THREE
        if any(len(cases) != 3 for cases in stressed):
            raise ValueError("missing stress controls")
    if name in ("uncertainty", "detuning", "geometry"):
        methods.update(physical=(1, (*THREE, "physical")), all_six=(1, SIX))
    counts = {}
    for label, (m, guards) in methods.items():
        flags = {a: [hit(r, a, m, guards) for r in rows] for a in ("faint", "strong")}
        flags["ordinary"] = [
            any(calls(r["arms"][a], m, guards) for a in ("pure", "variable"))
            for r in rows
        ]
        if "three" in methods:
            flags["stress"] = [
                any(calls(case, m, guards) for case in group.values())
                for group in stressed
            ]
        counts[label] = flags
    final = counts[next(reversed(counts))]
    if (
        sum(final["ordinary"]) != report["paired"]["harm"]
        or sum(final["faint"]) != report["paired"]["wins"] + report["paired"]["both"]
        or sum(final["strong"]) - sum(counts["six"]["strong"])
        != report["paired"]["strong_change"]
        or ("stress" in final and sum(final["stress"]) != report["challenges"]["after"])
    ):
        raise ValueError("recount differs from source report")
    changes = {}
    for old, new in (
        ("six", "expanded"),
        ("expanded", "three"),
        ("three", "physical"),
        ("physical", "all_six"),
        ("three", "all_six"),
        ("expanded", "all_six"),
    ):
        if new not in counts:
            continue
        for metric, left in counts[old].items():
            for i, (a, b) in enumerate(zip(left, counts[new][metric], strict=True)):
                key = f"{old}_to_{new}/{metric}"
                delta = contrast(a, b)
                changes.setdefault(key, Counter()).update(delta)
                if key != "six_to_expanded/faint":
                    continue
                row = rows[i]
                for category in (band(row), f"timing/{row['timing']}"):
                    changes.setdefault(category, Counter()).update(delta)
                if b and not a:
                    track = row["arms"]["faint"]
                    reason = (
                        "available"
                        if any(j < 6 for j in track["clock"])
                        else "missing_phase"
                        if any(j < 6 for j in track["period"])
                        else "missing_period"
                    )
                    changes[key][reason] += 1
    attrition = breakdown(rows)
    for m, method in enumerate(("six", "expanded")):
        count = attrition[method]["recovered"]
        ref = report["arms"]["faint"]
        field = ("cone", "expanded")[m]
        expected = (
            ref[field]["correct"] if name == "lattice" else ref[field + "_correct"]
        )
        if count != sum(counts[method]["faint"]) or count != expected:
            raise ValueError("different recovery totals")
    return {
        **detail,
        "attrition": attrition,
        "digest": digest,
        "effects": {k: effect(v) for k, v in changes.items()},
        "reviews": slots_at_cap(name, report["budget"], 40, "three" in methods),
        "tight": slots_at_cap(name, report["stress"], 32, "three" in methods),
    }


def slots_at_cap(name, budget, cap, guarded):
    # Queue counts are version-level. Do not treat the seven rotations as
    # independent sets of stars. Retain the same occupied size per rotation.
    if budget["cap"] != cap:
        raise ValueError("different review cap")
    cells = budget["cells"]
    slots = cells["cone_margin"]["occupied"]
    choices = {"original": cells["cone_margin"], "ranked": cells["cone_value"]}
    for method in ("margin", "value"):
        raw = (
            cells["expanded_" + method]
            if name == "lattice"
            else budget["unguarded"][method]
        )
        choices["expanded_" + method] = raw
    if guarded:
        choices["retained"] = cells["expanded_value"]
    out = {}
    for key, cell in choices.items():
        if (
            cell["correct"] + cell["off_target"] + cell["unknown"] != slots
            or cell["faint"] + cell["strong"] != cell["correct"]
        ):
            raise ValueError("queue counts differ")
        out[key] = {
            field: cell[field]
            for field in ("correct", "faint", "strong", "unknown", "off_target")
        }
        out[key]["slots"] = slots
    return out


def queue(panels, field):
    output = {}
    for subset, records in (
        ("shared", list(panels.values())),
        (
            "paired_six",
            [r for r in panels.values() if "three_to_all_six/faint" in r["effects"]],
        ),
    ):
        methods = sorted(set.intersection(*(set(r[field]) for r in records)))
        tables = {}
        for method in methods:
            counts = Counter()
            for r in records:
                counts.update(r[field][method])
            tables[method] = dict(counts)
        output[subset] = tables
    return output


def summarize(panels):
    keys = sorted(set().union(*(s["effects"] for s in panels.values())))
    output = {}
    for key in keys:
        included = [name for name, s in panels.items() if key in s["effects"]]
        data = [panels[name]["effects"][key] for name in included]
        totals = Counter()
        for row in data:
            totals.update({k: v for k, v in row.items() if isinstance(v, int)})
        total = effect(totals)
        omitted = [
            (total["wins"] - total["losses"] - r["wins"] + r["losses"])
            / (total["n"] - r["n"])
            for r in data
        ]
        total.update(included=included, omission_range=[min(omitted), max(omitted)])
        if key == "six_to_expanded/faint":
            total["random_effects"] = random_effects(data)
        output[key] = total
    return output


def earlier():
    out = {}
    for family, paths in {
        "supplied": ("round-six/transit", "round-eight/transfer"),
        "activity": ("round-nine/trial", "round-ten/trial"),
    }.items():
        total = Counter()
        groups = []
        for name in paths:
            r = read(ROOT / name / "result.json")
            aggregate = r["omit"]["none"]
            parts = next(
                r[k] for k in ("per_run", "by_first_sector", "groups") if k in r
            )
            if (
                len(parts) != 7
                or sum(p["hosts"] for p in parts.values()) != aggregate["hosts"]
            ):
                raise ValueError("incomplete group")
            if family == "supplied":
                keys = {
                    "n": "hosts",
                    "baseline": "separated",
                    "candidate": "guarded",
                    "wins": "gain",
                    "losses": "loss",
                    "singles": "guarded_singles",
                }
            else:
                keys = {
                    k: k
                    for k in (
                        "hosts",
                        "activity_correct",
                        "joint_correct",
                        "joint_controls",
                        "activity_controls",
                        "activity_clean",
                        "joint_clean",
                    )
                }
            subtotal = Counter()
            for group, part in parts.items():
                values = {k: part[v] for k, v in keys.items()}
                subtotal.update(values)
                groups.append(dict(values, study=name, group=group))
            for k, source in keys.items():
                if (
                    subtotal[k]
                    != aggregate[
                        {"gain": "gains", "loss": "losses"}.get(source, source)
                    ]
                ):
                    raise ValueError("group subtotal differs from report")
            total.update(subtotal)
        out[family] = {
            "groups": groups,
            "total": effect(total) if family == "supplied" else dict(total),
        }
    return out


def run(studies=STUDIES):
    panels = {s: panel(s) for s in studies}
    return {
        "reviews": queue(panels, "reviews"),
        "tight": queue(panels, "tight"),
        "kepler": summarize(panels),
        "attrition": {
            method: dict(
                sum(
                    (Counter(p["attrition"][method]) for p in panels.values()),
                    Counter(),
                )
            )
            for method in ("six", "expanded")
        },
        "panels": panels,
        **earlier(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
