"""Recover the original Kepler stitched HDU for a small QLP batch, within a hard DB cap."""

import argparse
from collections import Counter
from contextlib import closing
import fcntl
import io
import json
import os
from pathlib import Path
import sqlite3
import sys
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "joint"), str(HERE.parents[1] / "station")]
from archive_space import archive_has_room
import frames
import pixels
import store


def source(root, meta):
    import common
    from archive import kbonus, pointer
    import transit

    with store.snapshot(root / "station/index.db") as db:
        row = db.execute(
            "select doc from screens where id=? and kic=?",
            (meta["screen"], meta["kic"]),
        ).fetchone()
    if row is None:
        raise ValueError("No matching screen")
    doc = json.loads(row[0])
    item = doc["inputs"]["curve"]
    if (
        store.sha(store.encoded(doc).encode()) != meta["screen"]
        or item["url"] != kbonus(meta["kic"])
        or not 0 < item["bytes"] <= 5100480
        or not item["range"]
        or meta["periods"] != doc["result"]["primary"]["peaks"]
    ):
        raise ValueError("Changed original selection")
    n = item["bytes"]
    url = item["url"]
    if pointer(url).is_file():
        product = json.loads(pointer(url).read_bytes())
        if product.get("url") != url:
            raise ValueError("Changed pointer")
        raw = store.read_input(root, product)[:n]
        cost = 0
    else:
        with (
            common.archive_budget(url, lab=True),
            urlopen(
                Request(
                    url,
                    headers={
                        "User-Agent": "fOrbit/1 archived Kepler replay",
                        "Range": f"bytes=0-{n - 1}",
                    },
                ),
                timeout=90,
            ) as reply,
        ):
            if reply.status not in (200, 206):
                raise ValueError("Unexpected archive response")
            raw = reply.read(n)
            cost = len(raw)
    if len(raw) != n or store.sha(raw) != item["sha256"]:
        raise ValueError("Changed Kepler prefix")
    with fits.open(io.BytesIO(raw), memmap=False) as h:
        if (
            str(h[0].header["KEPLERID"]) != meta["kic"]
            or h[1].name != "LIGHTCURVE_STITCHED"
            or any(hdu.verify_checksum() != 1 for hdu in (h[0], h[1]))
        ):
            raise ValueError("Kepler product mismatch")
        curve = store.measured([transit.series(h[1].data, "observed")])
    actual = dict(
        periods=meta["periods"],
        bands=["K"],
        samples=[curve.shape[1]],
        screen=meta["screen"],
        source=item,
        transit_sha=store.sha(Path(transit.__file__).read_bytes()),
    )
    return store.encode(actual, curve), cost


def join(folder):
    held = pixels.excluded(folder.parents[1])
    with (
        store.snapshot(folder / "qlp.sqlite") as db,
        store.snapshot(folder / "prefixes.sqlite") as primary,
    ):
        for kic, key, text, data, checksum in db.execute(
            "select kic,object_key,metadata,data,checksum from measurements order by object_key"
        ):
            if kic in held:
                raise ValueError("Reservation changed since QLP selection")
            t, periods = store.decode(text, data, checksum)
            row = primary.execute(
                "select metadata,data,checksum from measurements where object_key=?",
                (key,),
            ).fetchone()
            if not row:
                continue
            k, old = store.decode(*row)
            sm, tm = json.loads(row[0]), json.loads(text)
            if (
                old != periods
                or sm["screen"] != tm["screen"]
                or key != store.sha(("watch-v1/" + tm["screen"]).encode())
            ):
                raise ValueError("Mismatched primary")
            yield key, k + t, periods


def main(root):
    os.environ["FORBIT_HOME"] = str(root)
    folder = root / "station/joint"
    stats = Counter()
    if not archive_has_room(root, bulk=True):
        raise SystemExit("Archive pressure")
    held = pixels.excluded(root)
    with store.snapshot(folder / "qlp.sqlite") as db:
        frames.verify(db)
        batch = db.execute(
            "select kic,object_key,metadata from measurements order by object_key limit 16"
        ).fetchall()
    with closing(sqlite3.connect(folder / "prefixes.sqlite")) as output:
        output.execute(
            f"pragma max_page_count={48 * store.MIB // output.execute('pragma page_size').fetchone()[0]}"
        )
        output.execute(store.SCHEMA)
        for k, key, text in batch:
            if k in held:
                stats["protected"] += 1
                continue
            if output.execute(
                "select 1 from measurements where object_key=?", (key,)
            ).fetchone():
                stats["unchanged"] += 1
                continue
            if not archive_has_room(root, bulk=True):
                stats["storage_pause"] += 1
                break
            meta = json.loads(text)
            try:
                (info, blob, checksum), cost = source(root, meta)
            except HTTPError as error:
                stats["http_" + str(error.code)] += 1
                if error.code in (429, 503):
                    break
                continue
            stats["fetched_bytes"] += cost
            if not archive_has_room(root, bulk=True):
                stats["storage_pause"] += 1
                break
            with output:
                output.execute(
                    "insert into measurements values(?,?,?,?,?,?)",
                    (k, key, meta["screen"], info, blob, checksum),
                )
            stats["written"] += 1
    for _, curves, _ in join(folder):
        stats["pairs"] += 1
        for curve in curves:
            stats[curve[0]] += len(curve[1])
    stats["db_bytes"] = (folder / "prefixes.sqlite").stat().st_size
    print(store.encoded(dict(stats)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    root = parser.parse_args().root.resolve(strict=True)
    os.umask(0o077)
    with (root / "station/joint/prefix.lock").open("a") as f:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main(root)
