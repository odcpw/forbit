"""Small external stress test on NASA's pixel-injected DR25 products. No candidate writes."""

from common import DATA, HERE, RAW, get, write_json, fb, sha, utc
import sys, time, json
from urllib.error import HTTPError
from astropy.io import fits
import numpy as np
from scipy.ndimage import median_filter
import screen, gpu

BASE = "https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/Simulated/"
QUARTERS = {10: 2011271113734, 11: 2012004120508, 13: 2012179063303, 14: 2012277125453}


def select(group):
    manifest = get(BASE + f"kplr_dr25_inj{group}_plti.txt", "text")
    choices = []
    with (RAW / manifest["sha256"]).open() as f:
        for line in f:
            if not line.strip() or not line.lstrip()[0].isdigit():
                continue
            x = line.split()
            try:
                k = int(x[0])
                p = float(x[2])
                mes = float(x[13])
                depth = float(x[5])
            except ValueError:
                continue
            if 2 <= p < 15 and mes >= 25 and depth >= 250 and float(x[6]) < 7:
                choices.append(
                    dict(
                        kic=k,
                        period=p,
                        depth=depth,
                        offset=x[12],
                        expected=mes,
                        archive_recovered=x[14],
                    )
                )
    return manifest, sorted(
        {row["kic"]: row for row in choices}.values(),
        key=lambda r: fb.identity({"k": r["kic"], "group": group}),
    )[:4]


def read(k, q, meta):
    path = RAW / meta["sha256"]
    if sha(path) != meta["sha256"]:
        raise ValueError("hash mismatch")
    with fits.open(path) as hd:
        h = hd[0].header
        if h["KEPLERID"] != k or h["QUARTER"] != q:
            raise ValueError("Wrong target or quarter")
        a = hd[1].data
        t, y, e, s = [
            a[n].astype(float)
            for n in ["TIME", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR", "SAP_FLUX"]
        ]
        good = (a["SAP_QUALITY"] == 0) & np.isfinite(t + y + e + s) & (e > 0) & (y > 0)
        t, y, e, s = [v[good] for v in (t, y, e, s)]
        if len(t) < 800:
            raise ValueError("insufficient samples")
        base = median_filter(y, 101)
        y /= base
        dy = (
            np.maximum(e / np.median(e), 0.5)
            * 1.4826
            * np.median(abs(y - np.median(y)))
        )
        return np.array([t, y, dy, s, np.full(len(t), q)])


def test(row, files):
    a = np.hstack([read(row["kic"], q, files[str(q)]) for q in sorted(map(int, files))])
    train = a[:, a[4] <= 11]
    peaks, _, _ = gpu.survey(train)
    r = screen.evaluate(a, peaks, polish=True)
    return dict(
        period=r["period"],
        grid=gpu.GRID_VERSION,
        peaks=peaks,
        matched=bool(abs(r["period"] / row["period"] - 1) < 0.0002),
        flags=r["flags"],
        early=r["training"],
        late=r["holdout"],
    )


def challenge():
    out = dict(
        utc=utc(),
        source=sha(HERE / "challenge.py"),
        version=screen.snapshot(),
        rows=[],
        catalogs={},
    )
    for group in [2, 3, 1]:
        src, rows = select(group)
        out["catalogs"][str(group)] = src
        print(group, len(rows), flush=True)
        for row in rows:
            k = row["kic"]
            files = {}
            item = dict(group=group, params=row, files=files)
            try:
                fallback = {
                    9: 2011177032512,
                    12: 2012088054726,
                    15: 2013011073258,
                    16: 2013098041711,
                    17: 2013131215648,
                }
                for q, epoch in {**QUARTERS, **fallback}.items():
                    if sum((int(u) <= 11) == (q <= 11) for u in files) >= 2:
                        continue
                    url = (
                        BASE
                        + f"light_curves/injected-light-curves-dr25-inj{group}/q{q}/kplr{k:09d}-{epoch}_INJECTED-inj{group}_llc.fits.gz"
                    )
                    try:
                        files[str(q)] = get(url, "text")
                    except HTTPError as exc:
                        if exc.code != 404:
                            raise
                        item.setdefault("missing_quarters", []).append(q)
                    time.sleep(0.15)
                if len(files) != 4:
                    raise ValueError("Insufficient quarters in the archive")
                item["test"] = test(row, files)
            except (ValueError, OSError) as exc:
                item["error"] = str(exc)
            print(
                k,
                item.get("test", {}).get("matched"),
                item.get("test", {}).get("flags"),
                item.get("error", ""),
                flush=True,
            )
            out["rows"].append(item)
    if not all(
        any(r["group"] == j and "test" in r for r in out["rows"]) for j in [1, 2, 3]
    ):
        raise ValueError("Missing comparison group")
    digest = fb.identity(out)
    write_json(DATA / (digest + ".json"), out)
    write_json(DATA / "nasa-challenge.json", dict(digest=digest))
    print(digest)


def replay():
    old = fb.read(
        DATA
        / (json.loads((DATA / "nasa-challenge.json").read_text())["digest"] + ".json")
    )
    if (
        old["source"] != sha(HERE / "challenge.py")
        or old["version"] != screen.snapshot()
    ):
        raise ValueError("Different challenge version")
    for row in old["rows"]:
        if "test" in row and test(row["params"], row["files"]) != row["test"]:
            raise ValueError(row["params"])
    print("Reproduced NASA challenge")


if __name__ == "__main__":
    if "verify" in sys.argv:
        replay()
    else:
        challenge()
