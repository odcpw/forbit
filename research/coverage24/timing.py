"""Select original rows from timestamps alone. Produces no light curves."""

import json
import re
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent / "round-eight/transfer"),
    str(HERE.parent / "calibration23"),
]
from spoc import load, require, retrieve, sha, write
import ranks


def digest(data):
    return sha(
        json.dumps(
            data, allow_nan=False, sort_keys=True, separators=(",", ":")
        ).encode()
    )


def roster():
    rows = load(HERE / "roster.json")["rows"]
    identifiers = {r["tic"]: r for r in rows}
    require(len(identifiers) == len(rows) > 0, "duplicate or missing host")
    for r in rows:
        require(
            r["slots"] == ranks.plan.phase_count(r["period"], r["hours"]) >= 2,
            "phase geometry",
        )
        require(
            r["sectors"] == sorted(set(r["sectors"]))
            and len(r["sectors"]) in (1, 2, 3, 10),
            "visit order",
        )
        for s, name in zip(r["sectors"], r["products"], strict=True):
            require(
                re.fullmatch(
                    rf"tess\d{{13}}-s{s:04d}-{r['tic']:016d}-\d{{4}}-s_lc\.fits", name
                ),
                "wrong product",
            )
        if "origin" in r:
            other = identifiers[r["origin"]]
            require(
                all(
                    r[k] == other[k]
                    for k in ("slots", "period", "hours", "epoch", "sectors")
                ),
                "clock changed",
            )
    return rows


def acquire(folder):
    from archive_space import usage, permits_download, GIB
    import shutil

    root = folder.parent
    expected = Path.home() / ".local/share/forbit"
    require(
        root.resolve() == expected.resolve() and not folder.is_symlink(),
        "station archive root required",
    )
    run = folder / "reservation.json"
    token = dict(seal=sha((HERE / "registration.json").read_bytes()))
    if not folder.exists():
        folder.mkdir(mode=0o700)
        write(run, token)
    require(
        load(run) == token and not (folder / "consumed.json").exists(),
        "unbound or expired directory",
    )
    rows = roster()
    jobs = [
        (folder, (s, f"{r['tic']:016d}", name))
        for r in rows
        for s, name in zip(r["sectors"], r["products"], strict=True)
    ]
    require(
        len(jobs) * 2_500_000 < GIB and not (folder / "coverage.json").exists(),
        "closed or over budget",
    )
    (folder / "fits").mkdir(mode=0o700, exist_ok=True, parents=True)
    with ThreadPoolExecutor(4) as pool:
        absent = 0
        for start in range(0, len(jobs), 32):
            require(
                permits_download(
                    usage(root, fresh=True) + GIB,
                    shutil.disk_usage(root).free,
                    bulk=True,
                ),
                "storage hold",
            )
            batch = jobs[start : start + 32]
            absent += list(pool.map(retrieve, batch)).count(None)
            print(start + len(batch), "of", len(jobs), "missing", absent, flush=True)


def stamps(path, tic, sector):
    raw = path.read_bytes()
    with fits.open(path, memmap=True) as hdus:
        end = 0
        for hdu in hdus:
            loc = hdu.fileinfo()
            require(loc["hdrLoc"] == end and "CHECKSUM" in hdu.header, "HDU layout")
            start = end
            end = loc["datLoc"] + loc["datSpan"]
            total = int(np.frombuffer(raw[start:end], dtype=">u4").sum(dtype=np.uint64))
            while total > 0xFFFFFFFF:
                total = (total & 0xFFFFFFFF) + (total >> 32)
            require(total == 0xFFFFFFFF, "HDU checksum")
        require(end == len(raw), "file boundary")
        h, ext = hdus[0].header, hdus[1].header
        require(
            h["TELESCOP"] == "TESS"
            and h["TICID"] == ext["TICID"] == tic
            and h["SECTOR"] == sector
            and ext.get("SECTOR", sector) == sector
            and ext["TIMESYS"] == "TDB"
            and ext["BJDREFI"] == 2457000
            and ext["BJDREFF"] == 0
            and ext["TIMEREF"] == "SOLARSYSTEM"
            and ext["TIMEUNIT"] == "d"
            and ext.get("TIMEZERO", 0) == 0
            and abs(ext["TIMEDEL"] * 86400 - 120) < 1e-4,
            "time or identity mismatch",
        )
        t = hdus[1].data["TIME"].astype(float)
        idx = np.flatnonzero(np.isfinite(t) & (hdus[1].data["QUALITY"] == 0))
    require(np.all(np.diff(t[idx]) > 0), "unordered timestamps")
    return t, idx


def support(row, all_times, idx):
    t = all_times[idx]
    if t.size < 6000 or np.ptp(t) < 15:
        return []
    p, e, d, k = row["period"], row["epoch"], row["hours"] / 24, row["slots"]
    cadence = 1 / 720
    h = int(np.floor(0.25 * d / cadence))
    shifts = (
        p * np.arange(k)[:, None, None] / k
        + d * np.array([-1, 0, 1])[None, :, None]
        + np.arange(-h, h + 1) * cadence
    )
    out = []
    for n in range(int(np.floor((t[0] - e) / p)), int(np.ceil((t[-1] - e) / p)) + 1):
        grid = e + n * p + shifts
        right = np.clip(np.searchsorted(t, grid), 1, len(t) - 1)
        loc = np.where(
            abs(t[right] - grid) < abs(t[right - 1] - grid), right, right - 1
        )
        ok = np.all(abs(t[loc] - grid) < cadence / 2, axis=(0, 1))
        if ok.sum() >= max(5, 0.7 * len(ok)):
            out.append((n, idx[loc[:, :, ok]]))
    if out:
        used = np.concatenate([x.ravel() for _, x in out])
        require(len(np.unique(used)) == used.size, "reused sample")
    return out


def encode(rows):
    # Signed cycle, offset count, then phase-major triplets of original row indices.
    chunks = []
    for n, a in rows:
        chunks.extend(
            [
                np.array([n, a.shape[-1]], dtype="<i4").tobytes(),
                a.astype("<i4").tobytes(),
            ]
        )
    return b"".join(chunks)


def timing(folder, row, s, name, save=False):
    path = folder / "fits" / name
    rec = dict(sector=s, cycles=0, offsets=0)
    if not path.is_file():
        return dict(rec, status="missing"), []
    rec["sha256"] = sha(path.read_bytes())
    try:
        times, indices = stamps(path, row["tic"], s)
    except (ValueError, KeyError, OSError, IndexError) as exc:
        return dict(rec, status="invalid metadata", error=type(exc).__name__), []
    support_rows = support(row, times, indices)
    data = encode(support_rows)
    target = folder / "support" / (name + ".i32")
    if save:
        with target.open("xb") as f:
            f.write(data)
    else:
        require(target.read_bytes() == data, "changed row support")
    return dict(
        rec,
        status="covered" if len(support_rows) >= 2 else "sparse",
        cycles=len(support_rows),
        offsets=sum(x.shape[-1] for _, x in support_rows),
        support=sha(data),
        baseline_days=round(float(times[indices[0]] - row["epoch"]), 3)
        if indices.size
        else None,
    ), support_rows


def coverage(folder, save=False):
    if save:
        (folder / "support").mkdir(mode=0o700)
    hosts = []
    for row in roster():
        visits = [
            timing(folder, row, s, name, save)[0]
            for s, name in zip(row["sectors"], row["products"], strict=True)
        ]
        best = max(visits, key=lambda v: (v["cycles"], v["offsets"], v["sector"]))
        hosts.append(
            dict(
                tic=row["tic"],
                visits=visits,
                latest=visits[-1]["sector"],
                chosen=best["sector"],
            )
        )
    return hosts
