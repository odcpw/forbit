"""Optional local measurement from previously spent inversions, with in-memory public FITS inputs."""

import argparse
import io
import json
import subprocess
import sys
import time
from collections import Counter
from hashlib import sha256
from pathlib import Path
from urllib.request import Request, urlopen

from audit import UNTIL, VERSION

# Private in-memory transport to the local fitter. Never persist this stream.
SQL = r"""
import json, sqlite3, sys
from contextlib import closing
until, version = sys.argv[1:]
query = "select kic,doc from trials where kind='inverse' and passed=1 and stamp<=?"
with closing(sqlite3.connect("file:index.db?mode=ro",uri=True,timeout=3)) as c:
    c.execute("pragma query_only=on")
    c.execute("begin")
    rows = []
    for k, doc in c.execute(query, (until,)):
        x = json.loads(doc)
        if x.get("version") != version: continue
        if (x.get("cpu") or {}).get("status") != "Needs review": continue
        if x.get("vetting",{}).get("state") != "clear": continue
        obs = c.execute("select doc from screens where kic=? and stamp<=?", (k, until)).fetchone()
        if obs is None: raise ValueError("comparison unavailable")
        y = json.loads(obs[0])["result"]
        if x["sha256"] != y["sha256"] or y["mode"] != "observed":
            raise ValueError("source changed")
        rows.append([int(k), x["bytes"], x["sha256"], x["cpu"]["period"],
                     x["vetting"], y["primary"]["period"]])
    if len(rows) != 6: raise ValueError("control count changed")
    print(json.dumps(rows))
"""


def refs(host):
    return json.loads(
        subprocess.check_output(
            [
                "ssh",
                "-o",
                "BatchMode=yes",
                "--",
                host,
                f"cd ~/.local/share/forbit/station && python -B - {UNTIL} {VERSION}",
            ],
            input=SQL.encode(),
        )
    )


def download(k, n, digest):
    if not (0 < n <= 5100480):
        raise ValueError("byte count")
    key = f"{k:09d}"
    url = f"https://archive.stsci.edu/hlsps/kbonus-bkg/lcs/{key[:4]}/{key}/hlsp_kbonus-bkg_kepler_kepler_kic-{key}_kepler_v1.0_lc.fits"
    request = Request(
        url, headers={"Range": f"bytes=0-{n - 1}", "User-Agent": "fOrbit/research"}
    )
    for i in range(2):
        try:
            with urlopen(request, timeout=30) as f:
                raw = f.read(n)
            if sha256(raw).hexdigest() != digest:
                raise ValueError("digest")
            return raw
        except OSError:
            if i:
                raise RuntimeError("Public product unavailable") from None
            time.sleep(3)


def measure(row):
    import numpy as np
    import transit
    import vetting
    from astropy.io import fits
    from astropy.timeseries import BoxLeastSquares

    k, n, digest, p, v, primary = row
    with fits.open(io.BytesIO(download(k, n, digest)), memmap=False) as hd:
        if hd[0].header["KEPLERID"] != k or hd[1].name != "LIGHTCURVE_STITCHED":
            raise ValueError("product")
        obs = np.asarray(hd[1].data).copy()
    rev = obs.copy()
    for q in np.unique(obs["QUARTER"]):
        ok = (
            (obs["QUARTER"] == q)
            & (obs["SAP_QUALITY"] == 0)
            & (obs["FLATTEN_MASK"] == 0)
            & np.isfinite(obs["TIME"].astype(float) + obs["PSF_FLAT_FLUX"])
            & (obs["PSF_FLAT_FLUX"] > 0)
        )
        if ok.sum() < 100:
            continue
        for col in ("PSF_FLAT_FLUX", "SAP_FLUX"):
            a = rev[col][ok]
            rev[col][ok] = 2 * np.nanmedian(a) - a
    t, f, dy, _, q = transit.series(rev, "observed")
    early = q <= 11
    # The CPU search already fixed the period on training quarters. Recover
    # only its best box duration and epoch on the original fine duration set.
    scan = BoxLeastSquares(t[early], f[early], dy[early]).power(
        [p], [0.05, 0.065, 0.08, 0.095, 0.11, 0.13, 0.16, 0.19, 0.22], oversample=10
    )
    d, e = float(scan.duration[0]), float(scan.transit_time[0])
    repeat = vetting.assess(rev, p, 24 * d, e)
    if any(v[x] != repeat[x] for x in ("apertures", "secondary", "state")):
        raise ValueError("original vet record not recovered")
    data = vetting.samples(obs)
    train = data[4] <= 11
    result = Counter()
    result["verified"] = 1
    result["bytes"] = n
    result["unperturbed_harmonic"] = any(
        abs(p / primary / h - 1) < 0.002 for h in (0.25, 1 / 3, 0.5, 1, 2, 3, 4)
    )
    vals = []
    for use in [train, ~train]:
        window = data[:, use]
        paired = vetting.depths(window, p, d, e, True)
        x = transit.events(window, p, d, e)
        y = np.array([r["depth_ppm"] for r in x])
        # Original samples, centered on the time of the putative inverted transit.
        vals.append(
            {
                "psf_brighter": paired["psf_ppm"] < 0,
                "sap_brighter": paired["sap_ppm"] < 0,
                "psf_snr_above_3": paired["snr"] <= -3,
                "majority_brighter": np.mean(y < 0) > 0.5,
                "still_brighter_without_strongest": np.delete(y, y.argmin()).mean() < 0,
            }
        )
    for key in vals[0]:
        result[key + "_both"] = int(all(x[key] for x in vals))
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("host")
    p.add_argument("checkout", type=Path)
    args = p.parse_args()
    for path, h in {
        "engine/transit.py": "c2870982db0f2f067d0babbb764b8aa308cc5d257092f91a5c20125e4dcce82d",
        "station/vetting.py": "7ca44a5a09a11af231b6b87e2381be13cf723aa31a67480135242e32f9166be8",
    }.items():
        src = (args.checkout / path).resolve()
        if sha256(src.read_bytes()).hexdigest() != h:
            raise ValueError("wrong source")
        sys.path.insert(0, str(src.parent))
    rows = refs(args.host)
    total = Counter()
    for row in rows:
        total.update(measure(row))
        print("Verified", total["verified"], file=sys.stderr)
        time.sleep(0.7)
    print(json.dumps(total, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
