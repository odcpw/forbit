"""Time-ordered triples drawn without photometric rankings from public SPOC lists."""

import os
import re
import secrets
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0, str(BASE / "round-eight/transfer"))
from spoc import INDEX, load, require, retrieve, sha, write

START = (14, 17, 20, 23, 47, 50, 53)
COUNT = 320


def choice(work, fetch=False):
    folder = work / "lists"
    if fetch:
        folder.mkdir(exist_ok=True)
    salt = work / "salt"
    if fetch and not salt.exists():
        with salt.open("x") as f:
            f.write(secrets.token_hex(32))
    key = salt.read_text().strip()
    require(re.fullmatch("[0-9a-f]{64}", key), "invalid salt")
    hashes, files, offers = {}, {}, {}
    for start in START:
        for sector in range(start, start + 3):
            p = folder / f"{sector}.txt"
            if fetch and not p.exists():
                with urlopen(
                    INDEX + f"tesscurl_sector_{sector}_lc.sh", timeout=60
                ) as r:
                    b = r.read(6000001)
                    require(
                        len(b) == int(r.headers["Content-Length"]) <= 6000000,
                        "truncated list",
                    )
                    p.write_bytes(b)
            data = p.read_bytes()
            hashes[str(sector)] = sha(data)
            files[sector] = {}
            for line in data.decode().splitlines():
                if line.startswith("#") or not line.strip():
                    continue
                m = re.fullmatch(
                    rf"curl -C - -L -o (tess\d{{13}}-s{sector:04d}-(\d{{16}})-\d{{4}}-s_lc\.fits) https://mast\.stsci\.edu/api/v0.1/Download/file/\?uri=mast:TESS/product/\1",
                    line.strip(),
                )
                require(m and m[2] not in files[sector], "bad row")
                files[sector][m[2]] = m[1]
            require(len(files[sector]) > 15000, "incomplete list")
        ids = set.intersection(*(set(files[s]) for s in range(start, start + 3)))
        offers[start] = iter(
            sorted(ids, key=lambda k: sha(f"{key}/{start}/{k}".encode()))
        )
    seen = set()
    rows = []
    for _ in range(COUNT):
        for start in START:
            tic = next(k for k in offers[start] if k not in seen)
            seen.add(tic)
            rows.append([start, tic, [files[s][tic] for s in range(start, start + 3)]])
    doc = {"lists": hashes, "salt": sha(key.encode()), "rows": rows}
    sel = work / "selection.json"
    if fetch and not sel.exists():
        write(sel, doc)
    require(doc == load(sel), "selection changed")
    return rows


def acquire(work):
    sys.path.insert(0, str(HERE))
    from cohort import LIMIT, select

    rows = choice(work, True)
    print(
        "Frozen order",
        len(rows),
        sha((work / "selection.json").read_bytes()),
        flush=True,
    )
    (work / "fits").mkdir(exist_ok=True)
    # Collect the first sector of each ordered proposal for the astrometric mask.
    with ThreadPoolExecutor(8) as pool:
        for start in range(0, len(rows), 70):
            tasks = [
                (work, (c, k, names[0])) for c, k, names in rows[start : start + 70]
            ]
            values = list(pool.map(retrieve, tasks))
            print(
                "First files",
                start + len(tasks),
                "missing in batch",
                values.count(None),
                flush=True,
            )
            require(values.count(None) < 10, "archive unavailable")
            # No need to retrieve the unused suffix once every group is full.
            stop = start + len(tasks)
            if stop >= LIMIT * len(START) and sum(
                1 for _ in select(work, rows[:stop])
            ) == LIMIT * len(START):
                break
    (work / "first.done").touch()


if __name__ == "__main__":
    os.umask(0o077)
    work = Path(sys.argv[1])
    require(not work.resolve().is_relative_to(BASE.parent), "private path required")
    acquire(work)
