"""Paired, offline period-recovery measurements on a fixed read-only list of Kepler files.

Run inside a benchmark checkout. No synthetic result is added to the science archive.
The first 20 entries are the speed set. The next 40 are separate injection hosts.
"""

import hashlib
import json
import resource
import sys
import time
from pathlib import Path
import numpy as np
from common import RAW, fb, sha, utc
import gpu
import screen


def inject(a, k):
    # Fixed seed per host, not per run. Integrate a trapezoid over each long cadence.
    seed = int(hashlib.sha256(("test-cadence-1:" + k).encode()).hexdigest()[:16], 16)
    rng = np.random.default_rng(seed)
    p = float(np.exp(rng.uniform(np.log(1.2), np.log(35))))
    epoch = float(a[0, 0] + rng.uniform(0, p))
    duration = float(rng.uniform(0.065, 0.125) * (p / 5) ** (1 / 3))
    depth = float(rng.choice([250, 500, 1000, 2500]))
    impact = float(rng.uniform(0.09, 0.23))
    phase = (a[0] - epoch + p / 2) % p - p / 2
    fraction = np.mean(
        [
            np.clip((0.5 - abs(phase + offset) / duration) / impact, 0, 1)
            for offset in np.linspace(-0.0094, 0.0094, 13)
        ],
        axis=0,
    )
    a = a.copy()
    a[1] -= fraction * depth * 1e-6
    a[3] *= 1 - fraction * depth * 1e-6
    return a, dict(period=p, epoch=epoch, hours=duration * 24, ppm=depth)


def run(row, mode):
    k, group, planets, digest = row
    path = RAW / digest
    if sha(path) != digest:
        raise ValueError("Changed curve")
    raw = path.read_bytes()[: screen.LIMIT]
    start = time.monotonic()
    cpu = time.process_time()
    if mode == "speed":
        r = screen.propose(k, raw, None, group, planets)
        record = dict(
            status=r["status"],
            period=r.get("period"),
            trials=r["trials"],
            gpu=r.get("seconds", 0),
            decision=not bool(r["flags"]),
            extended=not bool(r.get("extended", {"flags": [1]})["flags"]),
            source_hash=r["sha256"],
            profile_hash=fb.identity(r["profile"]),
        )
    else:
        a = screen.unpack(k, raw)[0]
        if planets:
            raise ValueError("Use off-catalogue hosts for synthetic controls")
        truth = None
        if mode == "inject":
            a, truth = inject(a, k)
        elif mode == "invert":
            a[1] = 2 - a[1]
        else:
            raise ValueError("bad mode")
        train = a[:, a[4] <= 11]
        if hasattr(gpu, "survey"):
            peaks, sec, trials = gpu.survey(train)
            result = screen.evaluate(a, peaks, polish=True)
        else:
            peaks, sec = gpu.scan(train)
            result = screen.evaluate(a, peaks)
            trials = gpu.COUNT
        record = dict(
            gpu=sec,
            trials=trials,
            truth=truth,
            peaks=peaks,
            decision=not bool(result["flags"]),
            **result,
        )
        if truth:
            record["proposed"] = bool(
                min(abs(x / truth["period"] - 1) for x in peaks) < 0.0002
            )
            record["error_ppm"] = abs(result["period"] / truth["period"] - 1) * 1e6
            record["recovered"] = record["error_ppm"] < 200 and record["decision"]
    return dict(
        kic=k,
        mode=mode,
        elapsed=time.monotonic() - start,
        cpu=time.process_time() - cpu,
        rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        **record,
    )


if __name__ == "__main__":
    items = json.loads(Path(sys.argv[1]).read_text())
    for mode in sys.argv[2:]:
        rows = items[:20] if mode == "speed" else items[20:60]
        assert len(rows) == (20 if mode == "speed" else 40)
        for row in rows:
            print(
                json.dumps(dict(run(row, mode), stamp=utc()), allow_nan=False),
                flush=True,
            )
            time.sleep(0.35)
