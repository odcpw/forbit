"""One-pass research sweep of every retained Kepler screen, without queue writes."""

import argparse
import hashlib
import json
from pathlib import Path
import sqlite3
import stitched

import numpy as np

from common import DB, HERE, utc
import screen
import sys

sys.path.insert(0, str(HERE / "benchmark"))
import transit_modes


def related(p, q):
    """Conservative coincidence hold, including simple integer aliases."""
    if not q or q <= 0:
        return False
    ratio = max(p, q) / min(p, q)
    return any(abs(ratio / h - 1) < 0.002 for h in (*range(1, 11), 1.5, 4 / 3, 5 / 4))


def residual(a, known):
    # A fixed mask cannot fit away other variability or learn from late flux.
    keep = np.ones(a.shape[1], bool)
    for v in known:
        p, e, d = v["period"], v["epoch"], v["hours"] / 24
        if not np.isfinite([p, e, d]).all() or not 0 < d < 0.3 * p:
            raise ValueError("Invalid catalogue transit")
        keep &= abs((a[0] - e + p / 2) % p - p / 2) > d + 0.01022
    return a[:, keep]


def measure(kic, raw, known, links):
    a, ra, dec, _ = screen.unpack(kic, raw)
    b = residual(a, known)
    out = dict(ra=ra, dec=dec, masked=a.shape[1] - b.shape[1])
    q, n = np.unique(b[4], return_counts=True)
    # Two adjacent early quarters, as late as possible, independent of score.
    pairs = [int(j) for j in q[(n >= 600) & (q <= 11)] if j - 1 in q[n >= 600]]
    if not pairs or np.count_nonzero((n >= 600) & (q > 11)) < 2:
        return dict(out, status="coverage")
    last = pairs[-1]
    early = b[:, np.isin(b[4], [last - 1, last])]
    out.update(quarters=[last - 1, last])
    modes = transit_modes.search(early, transit_modes.host(0, 0))["modes"]
    if not modes:
        return dict(out, status="no peak")
    # Freeze a single proposal. Use the station's CPU timing and shape checks
    # on all quarters. Later observations never trigger a retry.
    peak = modes[0]["period"]
    fit = screen.evaluate(b, [peak], polish=True)
    aliases = [
        v for v in known + (links or []) if related(fit["period"], v.get("period"))
    ]
    return dict(
        out,
        peak=peak,
        fit=fit,
        aliases=aliases,
        status=(
            "vetoed"
            if fit["flags"]
            else "catalogue missing"
            if links is None
            else "period overlap"
            if aliases
            else "inspect"
        ),
    )


def targets():
    cache = {p.stem for p in screen.CACHE.iterdir() if p.suffix in (".fits", ".k1")}
    seen = set()
    c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=10)
    try:
        for sid, kic, program, planets, links, h in c.execute("""
            SELECT id,kic,program,planets,links,json_extract(s.doc,'$.inputs.curve.sha256')
            FROM screens s JOIN stars USING(kic) LEFT JOIN coverage USING(kic)
            ORDER BY s.stamp DESC,s.id"""):
            if sid in cache and kic not in seen:
                seen.add(kic)
                yield dict(
                    screen=sid,
                    kic=kic,
                    program=program,
                    known=json.loads(planets),
                    links=json.loads(links) if links else None,
                    sha256=h,
                )
    finally:
        c.close()


def sweep(path):
    roster = list(targets())
    start = utc()
    with path.open("x") as f:
        for row in roster:
            try:
                raw = stitched.read(screen.CACHE / (row["screen"] + ".fits"))
                if hashlib.sha256(raw).hexdigest() != row["sha256"]:
                    raise ValueError("Screen input mismatch")
                data = measure(row["kic"], raw, row["known"], row["links"])
            except (
                OSError,
                ValueError,
                KeyError,
                TypeError,
                np.linalg.LinAlgError,
            ) as err:
                data = dict(status="incomplete", error=str(err)[:160])
            f.write(
                json.dumps(
                    dict(row, **data, started=start, total=len(roster)), allow_nan=False
                )
                + "\n"
            )
            f.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    sweep(parser.parse_args().output)
