"""Collect a fixed out-of-sample extension to Study C using public MPC astrometry."""

import json, sys, time
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "roadmap/precovery"))
import collect as c


def cohort(source, *, start=160):
    path = source / "tno.json"
    if (
        c.digest(path.read_bytes())
        != "49ad0051893e9fc781739d6c36ae52f45a7ed35ac0ebed811db2dba473e7ff6b"
    ):
        raise ValueError("list")
    previous = c.roster(path)
    if start not in (160, 224):
        raise ValueError("unknown cohort")
    c.COUNT = start + 64
    try:
        order = c.roster(path)
    finally:
        c.COUNT = 160
    if order[:160] != previous or set(previous) & set(order[160:]):
        raise ValueError("sample")
    return order[start:]


def fetch(source, out, *, start=160):
    out.mkdir(exist_ok=True, mode=0o700)
    for i, k in enumerate(cohort(source, start=start)):
        p = out / ("mpc-" + k + ".json")
        if p.exists():
            continue
        r = Request(
            c.OBS,
            method="GET",
            data=json.dumps({"desigs": [k], "output_format": ["ADES_DF"]}).encode(),
            headers={"Content-Type": "application/json"},
        )
        time.sleep(1.25)
        try:
            with urlopen(r, timeout=30) as response:
                b = response.read(c.LIMIT + 1)
            if len(b) > c.LIMIT:
                raise ValueError("large response")
            rows = json.loads(b)[0]["ADES_DF"]
            if not rows or any(str(row["permid"]) != k for row in rows):
                raise ValueError("identity")
            c.save(p, b)
            print(i + 1, flush=True)
        except HTTPError as ex:
            print(i + 1, "HTTP", ex.code, flush=True)
            if ex.code in (403, 429, 503):
                raise
        except (OSError, ValueError, KeyError, IndexError) as ex:
            print(i + 1, type(ex).__name__, flush=True)


if __name__ == "__main__":
    fetch(*map(Path, sys.argv[1:]))
