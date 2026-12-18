"""Custodian only. Recover sealed earlier predictions and select later products."""

import argparse
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
BLIND = HERE.parent / "blind"
sys.path[:0] = [str(HERE), str(BLIND)]
from enroll import ARCSEC, digest, load, require, sky, write
from prepare import commitment

from contrast import early


def positions(root, work):
    lock = load(BLIND / "lock.json")
    require(lock == commitment(root), "previous study changed")
    receipt = load(BLIND / "seal.json")
    for name in ("answers", "receipts"):
        require(
            digest(root / (name + ".json")) == receipt["receipt"][name],
            "assignment changed",
        )
    require(
        digest(root / "predictions.json") == receipt["predictions"]
        and digest(root / "packet/tasks.json") == receipt["receipt"]["tasks"],
        "archive changed",
    )
    plan = load(root / "plan.json")
    require(
        digest(root / "prior.json") == plan["prior"]
        and digest(root / "roster.json") == plan["roster"],
        "positions changed",
    )
    previous = load(root / "prior.json")
    history = load(work / "exposure.json")
    used = cKDTree(
        sky(
            history["current"]
            + history["previous"]
            + history["reserved"]
            + previous["sky"]
        )
    )
    fields = cKDTree(sky(previous["fields"]))
    excluded = set(map(int, history["ids"] + previous["tic"]))
    refs = load(root / "roster.json")
    rv = cKDTree(sky([[r["ra"], r["dec"]] for r in refs]))
    old = {int(r[3]): i for i, r in enumerate(plan["rows"])}
    require(len(old) == len(plan["rows"]), "duplicate targets")
    bins = {}
    for sector in range(1, 97):
        csv, txt = root / f"lists/{sector:03}.csv", root / f"products/{sector}.txt"
        require(
            [digest(csv), digest(txt)] == plan["lists"][str(sector)], "sector changed"
        )
        names = {
            int(tic): name
            for name, tic in re.findall(
                rf"^curl -C - -L -o (tess\d{{13}}-s{sector:04d}-(\d{{16}})-\d{{4}}-s_lc\.fits) ",
                txt.read_text(),
                re.MULTILINE,
            )
        }
        with csv.open() as stream:
            require(
                next(l for l in stream if not l.startswith("#")).strip()
                == "TICID,Camera,CCD,Tmag,RA,Dec",
                "sector schema",
            )
            table = np.loadtxt(stream, delimiter=",", usecols=(0, 4, 5))
        require(np.max(table[:, 0]) < 2**53, "TIC precision")
        xyz = sky(table[:, 1:])
        targets = np.flatnonzero(np.isin(table[:, 0], list(old)))
        neighbor = cKDTree(xyz).query(xyz[targets], k=2)[0][:, 1] * ARCSEC
        for j, u in enumerate(targets):
            tic = int(table[u, 0])
            i = old[tic]
            host, control, first, tag, _ = plan["rows"][i]
            if (
                sector <= first
                or tic in excluded
                or tic not in names
                or neighbor[j] <= 90
            ):
                continue
            v = xyz[u]
            d, idx = rv.query(v, k=2)
            if control:
                if d[0] * ARCSEC <= 360:
                    continue
            elif (
                d[0] * ARCSEC > 3 or d[1] * ARCSEC <= 90 or refs[idx[0]]["key"] != host
            ):
                continue
            if used.query(v)[0] * ARCSEC < 360 or fields.query(v)[0] * ARCSEC < 1440:
                continue
            bins.setdefault(i, []).append([sector, tag, names[tic]])
    return [
        [i, [visits[0], visits[-1]] if len(visits) > 1 else visits]
        for i, visits in sorted(bins.items())
    ]


def read(path, sector, tic, expected, flux):
    data = path.read_bytes()
    require(digest(path) == expected, "photometry changed")
    with fits.open(path, memmap=False) as doc:
        h, e = doc[0].header, doc[1].header
        require(
            h["TELESCOP"] == "TESS"
            and h["SECTOR"] == sector
            and h["TICID"] == e["TICID"] == int(tic)
            and e["EXTNAME"] == "LIGHTCURVE"
            and e["TIMESYS"] == "TDB"
            and e["BJDREFI"] == 2457000
            and e["BJDREFF"] == 0
            and e.get("TIMEZERO", 0) == 0
            and e["TIMEUNIT"] == "d"
            and abs(e["TIMEDEL"] * 86400 - 120) < 1.0e-4,
            "identity or time base",
        )
        end = 0
        for hdu in doc:
            meta = hdu.fileinfo()
            require(
                "CHECKSUM" in hdu.header and meta["hdrLoc"] == end, "missing checksum"
            )
            start = end
            end = meta["datLoc"] + meta["datSpan"]
            checksum = int(
                np.frombuffer(data[start:end], dtype=">u4").sum(dtype=np.uint64)
            )
            while checksum > 0xFFFFFFFF:
                checksum = (checksum & 0xFFFFFFFF) + (checksum >> 32)
            require(checksum == 0xFFFFFFFF, "damaged HDU")
        require(end == len(data), "bad FITS length")
        t = doc[1].data["TIME"].astype(float)
        good = (doc[1].data["QUALITY"] == 0) & np.isfinite(t)
        y = doc[1].data["PDCSAP_FLUX"].astype(float) if flux else None
        if flux == "early":
            good &= np.isfinite(y) & (y > 0)
        times = t[good]
        require(np.all(np.diff(times) > 0), "ordering")
        return times, y[good] if flux else None


def train(job):
    root, tok, expected, pred = job
    if expected is None:
        require(pred is None, "forecast without early data")
        return None
    p = root / "packet" / (tok + ".npy")
    require(digest(p) == expected, "changed early curve")
    return early(*np.load(p, allow_pickle=False), pred)


def prepare(root, work):
    require(not (work / "fits").exists(), "late data already present")
    roster = positions(root, work)
    rows, receipts, answers, tasks, old = [
        load(root / name)
        for name in (
            "plan.json",
            "receipts.json",
            "answers.json",
            "packet/tasks.json",
            "predictions.json",
        )
    ]
    jobs = []
    starts = []
    for i, _ in roster:
        k, control, sector, tic, name = rows["rows"][i]
        host, s, _, tokens = answers[i]
        require(
            k == host and s == sector and len(tokens) == (3 if control else 1),
            "early assignment",
        )
        t, y = read(root / "fits" / name, sector, tic, receipts[i], "early")
        require(len(t) > 0, "no clock origin")
        if tasks[tokens[0]]:
            data = np.load(root / "packet" / (tokens[0] + ".npy"), allow_pickle=False)
            require(
                np.array_equal(data[0], t - t[0]) and np.array_equal(data[1], y),
                "wrong early origin",
            )
        starts.append(float(t[0]))
        jobs.extend((root, k, tasks[k], old[k]) for k in tokens)
    with ProcessPoolExecutor(3) as pool:
        forecasts = list(pool.map(train, jobs, chunksize=3))
    output = []
    offset = 0
    for (i, visits), origin in zip(roster, starts, strict=True):
        n = len(answers[i][3])
        output.append([i, visits, origin, forecasts[offset : offset + n]])
        offset += n
    require(offset == len(forecasts), "missing early forecasts")
    write(work / "early.json", output)
    print(
        len(roster),
        "hosts",
        sum(len(v) for _, v in roster),
        "visits",
        offset,
        "earlier forecasts",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("prior", type=Path)
    p.add_argument("work", type=Path)
    args = p.parse_args()
    prepare(args.prior, args.work)
