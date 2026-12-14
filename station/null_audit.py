"""Replay the anonymous GPU-to-vetting audit, counting independent stars instead of draws."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import sys


def digest(obj):
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def analyze(rows):
    stats = Counter()
    hist = Counter()
    for hold, draws in rows:
        families = set()
        bad = False
        for family, index, short, long, mask in draws:
            tag = "random" if index == 0 else "extreme"
            if tag == "random":
                if family in families:
                    raise ValueError("Repeated random draw")
                families.add(family)
                bad |= bool(mask)
            stats[tag] += 1
            stats[tag + "_hits"] += bool(mask)
            for j, label in enumerate(("primary", "masked", "extended")):
                stats[tag + "_" + label] += bool(mask & (1 << j))
            level = max(short, long)
            band = (
                "under 10"
                if level < 10
                else "10-20"
                if level < 20
                else "20-50"
                if level < 50
                else "50+"
            )
            hist[(tag, band, "passes" if mask else "vetoed")] += 1
        if families != {0, 1}:
            raise ValueError("Missing paired controls")
        stats["hosts"] += 1
        stats["held"] += hold
        stats["any_random"] += bad
        stats["held_hits"] += bad and hold
    summary = dict(stats)
    for group, fail in (("hosts", "any_random"), ("held", "held_hits")):
        if stats[group] and not stats[fail]:
            summary[group + "_upper95"] = 1 - 0.05 ** (1 / stats[group])
    summary["histogram"] = {
        " / ".join(keys): count for keys, count in sorted(hist.items())
    }
    return summary


def export():
    from common import DATA, fb
    from research_kit import archive
    from reservoir import read
    from contextlib import closing

    folder = DATA / "null-search"
    run = json.loads((folder / "status.json").read_bytes())
    v = run["version"]
    rows = []
    with closing(read(folder / (v + ".sqlite"))) as db:
        ids = db.execute(
            "select digest,held,kic,sha256 from runs where digest is not null order by rowid"
        ).fetchall()
    for ident, held, k, h in ids:
        doc = fb.read(folder / (ident + ".json"))
        r = doc["result"]
        if (
            digest(doc["source"]) != v
            or r["input"] != h
            or str(r["kic"]) != str(k)
            or doc["held"] != bool(held)
        ):
            raise ValueError("Wrong source or host")
        draws = []
        for a in r["audits"]:
            ix = a["index"]
            family = ("shift", "block").index(a["family"])
            if (ix == 0) != a["random"]:
                raise ValueError("Unexpected sampling")
            peaks = r["maxima"][ix][family]
            mask = sum(
                1 << i
                for i, k in enumerate(("primary", "masked", "extended"))
                if k in a["branches"] and not a["branches"][k]["flags"]
            )
            draws.append([family, ix, *peaks, mask])
        rows.append([held, draws])
    result = analyze(rows)
    if (
        result["random_hits"] != run["random_hits"]
        or result["hosts"] != run["hosts"]
        or result["extreme"] + result["random"] != run["refits"]
    ):
        raise ValueError("Audit counters differ")
    data = dict(
        version=v,
        controls=run["controls"],
        skipped=run["skipped"],
        rows=rows,
        result=result,
    )
    d = digest(data)
    print(json.dumps(dict(digest=d, **result)), file=sys.stderr)
    return archive(
        {
            "audit.json": json.dumps(data, allow_nan=False).encode(),
            "audit.py": Path(__file__).read_bytes(),
            "README.md": (
                f"# fOrbit · survey null audit\n\nRun `python audit.py {d}` with Python 3.10 or later.\n\n"
                "Each anonymous row is one Kepler host with its holdout indicator and a group of correlated audits. "
                "Fields are family (0 quarter shift, 1 moving block), draw index, short and long GPU maxima and "
                "a mask of passing checks (1 primary, 2 masked, 4 extended). Index zero was selected in advance. "
                "Extreme draws are diagnostic only. Zero-event upper bounds assume independent representative hosts. "
                "These describe pre-catalogue vetting on these noise surrogates. They cannot establish a sky-wide discovery rate "
                "or a probability that any candidate is real. Raw files and unaudited draws are omitted.\n"
            ).encode(),
        }
    )


if __name__ == "__main__":
    if sys.argv[1] == "export":
        sys.stdout.buffer.write(export())
    else:
        d = json.loads(Path(__file__).with_name("audit.json").read_bytes())
        if digest(d) != sys.argv[1] or analyze(d["rows"]) != d["result"]:
            raise SystemExit("audit failed")
        print(json.dumps(d["result"], indent=2))
