"""Recompute the paired brightening comparison from a closed fOrbit batch using Python alone."""

import hashlib
import json
import math
from pathlib import Path


def digest(x):
    return hashlib.sha256(
        json.dumps(x, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def hit(peak, truth, edges):
    period = truth["period"]
    if abs(peak["period"] / period - 1) > 0.0002:
        return False
    offset = (peak["epoch"] - truth["epoch"] + period / 2) % period - period / 2
    return all(
        abs(offset + round((t - peak["epoch"]) / period) * (peak["period"] - period))
        <= truth["width"] / 2
        for t in edges
    )


def verify(bundle, expected):
    plan = bundle["plan"]
    n = plan["batch"]
    result = bundle["result"]
    rows = bundle["rows"]
    hosts = bundle["hosts"]
    if (
        digest(plan) != bundle["version"]
        or digest(rows) != expected
        or result["digest"] != expected
    ):
        raise ValueError("Protocol or measurement digest mismatch")
    if (
        len(rows) != n
        or len(hosts) != n
        or any(len({x[k] for x in hosts}) != n for k in ("gaia", "kic", "sha256"))
    ):
        raise ValueError("Incomplete or repeated inputs")
    wins = losses = extra = skipped = before = after = 0
    strata = [[0, 0] for _ in range(4)]
    for i, row in enumerate(rows):
        if "cases" not in row:
            if row.get("skip") != "coverage":
                raise ValueError("Unexpected missing outcome")
            skipped += 1
            continue
        cases = row["cases"]
        a, b = [
            any(hit(p, row["truth"], row["edges"]) for p in cases["signal"][k])
            for k in ("baseline", "candidate")
        ]
        wins += b and not a
        losses += a and not b
        before += a
        after += b
        strata[i % 4][0] += a
        strata[i % 4][1] += b
        extra += any(
            cases[k]["candidate"] and not cases[k]["baseline"]
            for k in ("unchanged", "sinusoid", "flare")
        )
    discordant = wins + losses
    prob = (
        sum(math.comb(discordant, j) for j in range(wins, discordant + 1))
        / 2**discordant
    )
    summary = dict(
        baseline=before,
        candidate=after,
        wins=wins,
        losses=losses,
        extra=extra,
        skipped=skipped,
        strata=strata,
        promoted=False,
    )
    if any(result[k] != v for k, v in summary.items()) or not math.isclose(
        prob, result["paired_p"], abs_tol=1e-15, rel_tol=1e-13
    ):
        raise ValueError("Paired comparison mismatch")
    return dict(summary, paired_p=prob)


def package(number):
    """Build the read-only export on demand. Open hosts and unrelated runs stay private."""
    import io
    import zipfile
    from contextlib import closing
    import reservoir as store
    from common import DATA, HERE

    with closing(store.read(store.path("analysis"))) as c:
        receipt = c.execute(
            "select stamp,doc from cycles where number=?", (number,)
        ).fetchone()
        if not receipt or number < 1:
            raise ValueError("No closed batch")
        ((version, start, plan),) = c.execute(
            "select version,start,doc from protocol"
        ).fetchall()
        plan = json.loads(plan)
        n = plan["batch"]
        hosts, rows = [], []
        for k, gaia, h, doc in c.execute(
            "select k,gaia,digest,doc from blind where id between ? and ? order by id",
            (n * (number - 1) + 1, n * number),
        ):
            if doc is None:
                raise ValueError("Unfinished entry")
            hosts.append(dict(kic=k, gaia=gaia, sha256=h))
            rows.append(json.loads(doc))
    result = json.loads(receipt[1])
    data = dict(
        version=version,
        plan=plan,
        start=start,
        batch=number,
        closed=receipt[0],
        result=result,
        hosts=hosts,
        rows=rows,
    )
    verify(data, result["digest"])
    files = {
        "batch.json": json.dumps(data, indent=2, allow_nan=False).encode(),
        "replay.py": (HERE / "cycle_replay.py").read_bytes(),
        "README.md": (
            f"# fOrbit brightening comparison, closed batch {number}\n\n"
            "Extract this folder and run the following command with Python 3.10 or later. "
            "Compare the measurement digest with the one on the observatory page.\n\n"
            f"`python replay.py {result['digest']}`\n\n"
            "The offline check independently scores periods and accumulated phase error, "
            "counts extra triggers on control stars and recomputes the paired binomial tail. "
            "The measurement digest covers ordered rows. Host identifiers and input hashes provide provenance. "
            "Archived search and scoring sources are included for inspection. "
            "The kit replays measured outcomes and omits raw light curves and GPU execution.\n\n"
            "Each row uses the same host for both methods. Skips remain in the denominator. "
            "The four groups cycle through injected shapes and periods. "
            "Successive batches are descriptive. Repeated looks preclude using a favorable batch to promote the method. "
            "Injected signals do not establish any discovery.\n"
        ).encode(),
    }
    for group in (plan["files"], plan["source"]["files"]):
        for name, h in group.items():
            if Path(name).name != name:
                raise ValueError("Invalid source name")
            src = (DATA / "versions" / digest(group) / name).read_bytes()
            if hashlib.sha256(src).hexdigest() != h:
                raise ValueError("Source version mismatch")
            files["source/" + name] = src
    files["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {name}\n" for name, data in files.items()
    ).encode()
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w") as z:
        for name, contents in files.items():
            z.writestr(
                zipfile.ZipInfo(name), contents, compress_type=zipfile.ZIP_DEFLATED
            )
    return out.getvalue()


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("digest", help="Measurement hash shown by the station")
    args = parser.parse_args()
    print(
        json.dumps(
            verify(
                json.loads(Path(__file__).with_name("batch.json").read_bytes()),
                args.digest,
            ),
            indent=2,
        )
    )
