"""Descriptive failure analysis chosen AFTER unblinding. Never used by the detector."""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from model import RIDGE, contrasts, profile
from record import EMPTY, assignment, digest, evaluate, load, require, sha


def original(t, y, other):
    """Compare fixed dip and smooth Fourier bases in the original unplanted PDCSAP."""
    p, h, w = other
    angle = 2 * np.pi * (t - h) / p
    sine = np.array(
        [np.cos(angle), np.sin(angle), np.cos(2 * angle), np.sin(2 * angle)]
    )
    g, n = contrasts(t, np.vstack([-y, profile(t, np.array([other])), sine]))

    def score(cols):
        x = g[np.ix_(cols, cols)] + RIDGE * np.eye(len(cols))
        c = g[cols, 0]
        d = np.linalg.solve(x, c)
        r = g[0, 0] + 2e-6
        return (2 + n / 2) * np.log(r / (r - c @ d)) - 0.5 * np.linalg.slogdet(
            x / RIDGE
        )[1], d[0]

    dip, depth = score([1])
    smooth, _ = score([2, 3, 4, 5])
    both, remaining = score([1, 2, 3, 4, 5])
    return {
        "positive_dip_over_25": depth > 0 and dip >= 25,
        "smooth_beats_dip": smooth > max(0, dip),
        "dip_adds_25_after_smooth": remaining > 0 and both - smooth >= 25,
        "width_at_least_ten_hours": w * 24 >= 10,
    }


def describe(folder=None):
    require(evaluate(HERE) == load(HERE / "result.json"), "ledger changed")
    if folder:
        predictions = load(folder / "predictions.json")
        cases = load(folder / "cases.json")
        require(digest(cases) == load(HERE / "lock.json")["cases"], "different arrays")
    out = Counter()
    diagnostics = Counter()
    for line in (HERE / "pairs.jsonl").read_text().splitlines():
        (_, _, truth, tags), fits, controls = json.loads(line)
        raw = [assignment(x, truth) == "hit" for x in fits]
        burden = [any(row[i] != EMPTY for row in controls) for i in range(2)]
        if raw[0] != raw[1]:
            out["raw_gain" if raw[1] else "raw_loss"] += 1
        if burden[0] != burden[1]:
            out["control_added" if burden[1] else "control_removed"] += 1
        for i in range(2):
            if raw[i] and not burden[i] and (not raw[1 - i] or burden[1 - i]):
                label = "gain" if i else "loss"
                out[label + ("_both_correct" if raw[1 - i] else "_other_missed")] += 1
        if not folder or not burden[1]:
            continue
        rows = [predictions[k][1] for k in tags[1:]]
        require(
            all(digest(v) == c[1] for v, c in zip(rows, controls, strict=True)),
            "changed clocks",
        )
        single, _, binary = rows
        if single and binary:
            diagnostics["both_single_and_binary"] += 1
            left, right = sorted(single), sorted(binary)
            if all(
                abs(a[0] / b[0] - 1) <= 0.001 for a, b in zip(left, right, strict=True)
            ):
                diagnostics["both_periods_agree"] += 1
        if binary and any(abs(2 * x[0] / truth[0][0] - 1) <= 0.001 for x in binary):
            diagnostics["binary_includes_half_primary"] += 1
        if not single:
            continue
        match = [abs(x[0] / truth[0][0] - 1) <= 0.001 for x in single]
        if sum(match) != 1:
            diagnostics["single_no_unique_match"] += 1
            continue
        diagnostics["single_one_period_matches"] += 1
        path = folder / "inputs" / (tags[2] + ".npz")
        require(sha(path.read_bytes()) == cases[tags[2]], "bad original")
        with np.load(path, allow_pickle=False) as data:
            flags = original(data["t"], data["y"], single[match.index(False)])
        diagnostics.update({k: int(v) for k, v in flags.items()})
    result = {"paired": out}
    if folder:
        result["post_selection"] = diagnostics
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--anonymous", type=Path)
    args = parser.parse_args()
    print(json.dumps(describe(args.anonymous), indent=2, sort_keys=True))
