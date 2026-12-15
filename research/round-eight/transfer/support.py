"""Descriptive upper limits from time coverage alone. Run only after reveal."""

import argparse
import csv
import json
import sys
import tempfile
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from experiment import (
    HERE,
    D,
    base,
    digest,
    generate,
    load,
    lock,
    ref,
    require,
    sha,
    verify,
)


def possible(t, first, second):
    """Necessary geometric support for a vote, even if the dip is arbitrarily strong."""
    p, h, w = first
    q, e, v = second
    mid = (t[0] + t[-1]) / 2
    sky = base.curve(t, np.zeros_like(t))
    keep = abs(base.phase(t, p, h)) > (w + D) / 2 + D
    clean = base.curve(t[keep], np.zeros(keep.sum()))

    def eligible(cycles, centre):
        return len(cycles) >= 3 and cycles[0] <= centre < cycles[-1]

    def rankable(flags):
        return bool(flags[0] and sum(flags[1:]) >= 12)

    primary, separated, guarded = [], [], []
    for j in range(16):
        phase = h + j * p / 16
        cycles = ref.events(sky, p, phase, w, 1).cycle
        primary.append(eligible(cycles, (mid - phase) / p))
        a = e + j * q / 16
        idx = ref.events(sky, q, a, v, 1).cycle
        free = idx[abs(base.phase(a + q * idx, p, h)) > (w + v) / 2 + D]
        z = ref.events(clean, q, a, v, 1).cycle
        separated.append(eligible(free, (mid - a) / q))
        guarded.append(eligible(np.intersect1d(free, z), (mid - a) / q))
    anchor = rankable(primary)

    def reason(flags):
        if not anchor:
            return "primary"
        if not flags[0]:
            return "second_clock"
        if not rankable(flags):
            return "comparison_phases"
        return "eligible"

    return reason(separated), reason(guarded)


def support(folder):
    cases = load(folder / "cases.json")
    require(digest(cases) == load(HERE / "lock.json")["cases"], "unmatched series")
    spans = []
    tallies = {arm: defaultdict(Counter) for arm in ("separated", "guarded")}
    with (HERE / "votes.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tag = row["pair_id"]
            path = folder / "inputs" / (tag + ".npz")
            require(sha(path.read_bytes()) == cases[tag], "case changed")
            with np.load(path, allow_pickle=False) as a:
                t = a["t"]
                spans.append(float(np.ptp(t)))
                reasons = possible(t, a["first"], a["second"])
            for i, (name, reason) in enumerate(zip(tallies, reasons, strict=True)):
                tallies[name][row["run"]][reason] += 1
                require(
                    reason == "eligible"
                    or row["pair_votes"][i] == row["single_votes"][i] == "0",
                    "positive vote without geometric support",
                )
    return {
        "totals": {
            name: sum(groups.values(), Counter()) for name, groups in tallies.items()
        },
        "per_sector": tallies,
        "span_days_min_median_max": np.round(
            [min(spans), np.median(spans), max(spans)], 3
        ).tolist(),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "folder",
        type=Path,
        help="private anonymous directory or reserve with --rebuild",
    )
    p.add_argument(
        "--rebuild",
        action="store_true",
        help="regenerate anonymous inputs from original files",
    )
    args = p.parse_args()
    with redirect_stdout(sys.stderr):
        verify()
        if args.rebuild:
            with lock(args.folder), tempfile.TemporaryDirectory(dir=args.folder) as d:
                generate(args.folder, Path(d), replay=True)
                data = support(Path(d) / "anonymous")
        else:
            data = support(args.folder)
    print(json.dumps(data, sort_keys=True, indent=2))
