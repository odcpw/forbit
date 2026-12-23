"""Join locked localization decisions to the Gaia key only after prediction."""

from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from capture import encode, fields, read, require, sha


def summarize():
    inputs = fields()
    key = read(HERE / "key.json")
    doc = read(HERE / "predictions.json")
    require(
        sha(encode(key)) == read(HERE / "fields.json")["key_sha256"], "changed labels"
    )
    require(
        doc["coverage"] == sha((HERE / "coverage.json").read_bytes()),
        "changed coverage",
    )
    require(
        sha(encode(doc)) == (HERE / "predictions.sha256").read_text().strip(),
        "predictions changed",
    )
    totals = {}
    matched = Counter()
    status = Counter()
    for r, k, p in zip(inputs, key, doc["rows"], strict=True):
        require(k["field"] == p["field"] == r["field"], "misaligned data")
        truth = k["source"]
        require(truth in [0, 1], "wrong key")
        bright = int(k["magnitude"][1] < k["magnitude"][0])
        status[p["status"]] += 1
        choices = dict(brighter=bright)
        for test in ("real", "placebo"):
            for name in ("early", "late", "joint", "guarded"):
                choices[test + "_" + name] = p.get(test, {}).get(name)
        for arm in (
            "all",
            "fainter" if bright != truth else "brighter",
            "under_pixel" if k["separation"] < 21 else "wider",
        ):
            for method, guess in choices.items():
                require(guess in (0, 1, None), "invalid decision")
                tally = totals.setdefault(arm, {}).setdefault(
                    method, dict(right=0, wrong=0, held=0)
                )
                tally[
                    "held" if guess is None else "right" if guess == truth else "wrong"
                ] += 1
        if p["status"] == "scored":
            matched[
                str(choices["real_early"] == truth)
                + "/"
                + str(choices["real_joint"] == truth)
            ] += 1
    return dict(
        total=len(inputs),
        counts=totals,
        paired_early_joint=dict(matched),
        availability=dict(status),
        promoted=False,
    )


if __name__ == "__main__":
    out = encode(summarize())
    if (HERE / "results.json").exists():
        require((HERE / "results.json").read_bytes() == out, "recount differs")
    sys.stdout.buffer.write(out)
