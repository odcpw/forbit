"""Independent recount of public coverage24 measurements. No FITS, network or study imports."""

from collections import Counter, defaultdict
from hashlib import sha256
import json
import math
import sys
from pathlib import Path

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Usage: python -BI independent.py PUBLIC_STUDY_DIRECTORY")
base = Path(sys.argv[1])


def read(file):
    return (base / file).read_bytes()


def digest(raw):
    return sha256(raw).hexdigest()


def tail(ranks, k):
    """Bounded compositions via inclusion-exclusion, not convolution."""
    n, s = len(ranks), sum(ranks) - len(ranks)
    ways = sum(
        (-1) ** j * math.comb(n, j) * math.comb(n + s - j * k, n)
        for j in range(s // k + 1)
    )
    return [ways, k**n]


def decision(v, z, k):
    assert (v["sector"], v["cycles"]) == (z["sector"], z["cycles"])
    assert (v["status"] == "covered") == (v["cycles"] >= 2)
    scores = z["scores"]
    if v["status"] != "covered":
        assert z["status"] == v["status"]
    else:
        assert z["status"] in ("scored", "invalid locked flux")
    assert (z["status"] == "scored") == bool(scores)
    assert type(z["wins"]) is int and 0 <= z["wins"] <= z["cycles"]
    if not scores:
        assert z["wins"] == 0
        return (False, False, False), k
    assert len(scores) == k and all(map(math.isfinite, scores))
    x = scores[0]
    rank = k if x <= 0 else k - sum(y < x for y in scores)
    win = rank == 1
    return (True, win, win and z["wins"] > z["cycles"] // 2), rank


reg = json.loads(read("registration.json"))
assert (
    digest(read("registration.json"))
    == "2f0366e7fc10d84c23d33b75e8b124dba441572f1b02264811138c0d426bfcba"
)
assert digest(read("roster.json")) == reg["protocol"]["inputs"]["roster.json"]
data = json.loads(read("roster.json"))["rows"]
raw = read("coverage.json")
assert digest(raw) == read("coverage.sha256").decode().strip()
lock = json.loads(raw)
assert lock["registration"] == digest(
    json.dumps(reg, sort_keys=True, separators=(",", ":")).encode()
)
results = json.loads(read("results.json"))
assert results["coverage"] == digest(raw)
report = results["summary"]
assert report["promoted"] is False
flags = ("measured", "trigger", "persistent")
records, chosen, series, products = defaultdict(list), {}, {}, set()
for r, h, y in zip(data, lock["rows"], results["rows"], strict=True):
    t = r["tic"]
    assert h["tic"] == t == y["tic"] and t not in chosen
    vs = h["visits"]
    assert [v["sector"] for v in vs] == r["sectors"]
    i = max(
        range(len(vs)),
        key=lambda j: (vs[j]["cycles"], vs[j]["offsets"], vs[j]["sector"]),
    )
    assert (
        h["chosen"] == vs[i]["sector"]
        and h["latest"] == max(r["sectors"]) == vs[-1]["sector"]
    )
    for v in vs:
        if "sha256" in v:
            assert v["sha256"] not in products
            products.add(v["sha256"])
        else:
            assert v["status"] == "missing"
    k = r["slots"]
    assert 2 <= k == min(8, math.floor(24 * r["period"] / (2.6 * r["hours"])))
    assert ("noise" in y) == (r["cohort"] in ("planet", "binary"))
    for key in ("observed", "noise"):
        if key not in y:
            continue
        label = r["cohort"] if key == "observed" else key
        states, ranks = zip(
            *(decision(v, z, k) for v, z in zip(vs, y[key], strict=True))
        )
        records[label].append((states[-1], states[i], i != len(vs) - 1))
        if key == "observed":
            chosen[t] = states[i]
            if len(vs) == 10:
                s = report["series"][str(t)]
                assert s["seal"] == reg["series"][str(t)] and s["promoted"] is False
                assert (
                    list(ranks) == s["ranks"]
                    and tail(ranks, k) == s["rank_tail_fraction"]
                )
                robust = max(tail(ranks[:j] + ranks[j + 1 :], k) for j in range(10))
                assert robust == s["drop_best_fraction"]
                series[str(t)] = (label, k, robust)
assert set(series) == set(reg["series"]) == set(report["series"])
assert set(records) == set(report["groups"])
print(
    "Hosts",
    len(data),
    "unique products received",
    len(products),
    "coverage",
    digest(raw),
)
for label, rows in records.items():
    joint = [(a, b) for a, b, _ in rows if a[0] and b[0]]
    counts = dict(
        hosts=len(rows), switched=sum(c for _, _, c in rows), joint=len(joint)
    )
    for j, flag in enumerate(flags):
        counts["latest_" + flag] = sum(a[j] for a, _, _ in rows)
        counts["chosen_" + flag] = sum(b[j] for _, b, _ in rows)
        for suffix, pairs in [("_", [(a, b) for a, b, _ in rows]), ("_joint_", joint)]:
            diff = Counter(b[j] - a[j] for a, b in pairs)
            counts[flag + suffix + "gains"] = diff[1]
            counts[flag + suffix + "losses"] = diff[-1]
    assert counts == report["groups"][label], label
    print(
        label,
        "enrolled",
        len(rows),
        "latest/chosen/persistent",
        counts["latest_trigger"],
        counts["chosen_trigger"],
        counts["chosen_persistent"],
        "measurable",
        counts["chosen_measured"],
        "chosen trigger fraction",
        round(counts["chosen_trigger"] / len(rows), 4),
    )
near = [(chosen[r["origin"]], chosen[r["tic"]]) for r in data if r["cohort"] == "near"]
for j, category in enumerate(("both_measured", "both_triggered", "both_persistent")):
    assert sum(a[j] and b[j] for a, b in near) == report["pairs"][category]
print("Near field joint measurements and triggers", report["pairs"])
print(
    "Jointly measured source/near trigger table",
    Counter((a[1], b[1]) for a, b in near if a[0] and b[0]),
)
print("Ten-sector worst deletion tails", series)
print(
    "All public counts and rank comparisons agree. Per-cycle win counts used as published."
)

# Descriptive split by source clock. A short period can allow fewer decoys.
source_group = {row["tic"]: row["cohort"] for row in data}
for kind in ("planet", "binary"):
    controlled = [
        row
        for row in data
        if row["cohort"] == "distant" and source_group[row["origin"]] == kind
    ]
    print("Control clocks from", kind, "stars", len(controlled))
    for flag in (1, 2):
        print(
            ("trigger" if flag == 1 else "persistent"),
            "source vs distant",
            Counter(
                (chosen[row["origin"]][flag], chosen[row["tic"]][flag])
                for row in controlled
                if chosen[row["origin"]][0] and chosen[row["tic"]][0]
            ),
        )
print(
    "Product statuses",
    Counter(item["status"] for host in results["rows"] for item in host["observed"]),
)
