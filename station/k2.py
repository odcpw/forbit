"""A low-volume K2 feed using the official MAST long-cadence manifests."""

import io
import json
import re
import time
import traceback
from urllib.error import HTTPError

from astropy.io import fits
import numpy as np
from scipy.ndimage import median_filter
from common import DATA
import reservoir as store
from tica import request

BASE = "https://archive.stsci.edu/missions/k2/"
CAMPAIGNS = (5, 8, 14, 3, 6, 16, 1, 12, 4, 15, 2, 17, 7, 13, 18)


def manifest(campaign):
    raw, _ = request(
        BASE + f"download_scripts/lightcurves/all/c{campaign}_lc_all_wget.txt"
    )
    urls = re.findall(
        r"https://archive\.stsci\.edu/missions/k2/lightcurves/c"
        + str(campaign)
        + r"/\d+/\d+/ktwo2\d{8}-c"
        + f"{campaign:02}"
        + r"_llc\.fits\b",
        raw.decode(),
    )
    if len(urls) < 100:
        raise ValueError("Missing K2 long-cadence manifest")
    # A reproducible mix of target ID ranges. No execution of downloaded scripts.
    import random

    random.Random(9418 + campaign).shuffle(urls)
    return urls


def unpack(url, raw):
    match = re.search(r"ktwo(\d+)-c(\d+)_llc\.fits$", url)
    with fits.open(io.BytesIO(raw), memmap=False) as h:
        head = h[0].header
        if (
            not match
            or head["MISSION"] != "K2"
            or head["KEPLERID"] != int(match[1])
            or head["CAMPAIGN"] != int(match[2])
            or h[1].name != "LIGHTCURVE"
            or any(ext.verify_checksum() != 1 or ext.verify_datasum() != 1 for ext in h)
        ):
            raise ValueError("Invalid K2 product")
        d = h[1].data
        t, f, e, s = [
            d[x].astype(float)
            for x in ("TIME", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR", "SAP_FLUX")
        ]
        mask = (
            (d["SAP_QUALITY"] == 0)
            & np.isfinite(t + f + e + s)
            & (f > 0)
            & (e > 0)
            & (s > 0)
        )
        t, f, e, s = [v[mask] for v in (t, f, e, s)]
        meta = dict(
            name="EPIC " + match[1],
            campaign=head["CAMPAIGN"],
            ra=head["RA_OBJ"],
            dec=head["DEC_OBJ"],
        )
        if len(t) < 800 or np.ptp(t) < 30 or np.any(np.diff(t) <= 0):
            return meta, None
        # Detrend uninterrupted chunks independently. No filter spans the temporal split.
        late = t >= t[0] + 0.65 * np.ptp(t)
        pieces = []
        for ix in np.split(
            np.arange(len(t)),
            np.flatnonzero((np.diff(t) > 0.16) | (np.diff(late) != 0)) + 1,
        ):
            if len(ix) < 96:
                continue
            trend = median_filter(f[ix], size=73, mode="reflect")
            y = f[ix] / trend
            sigma = 1.4826 * np.median(abs(y - np.median(y)))
            error = np.maximum(e[ix] / trend, sigma)
            pieces.append(np.array([t[ix], y, error, s[ix], late[ix].astype(float)]))
        return meta, np.hstack(pieces) if pieces else None


def main():
    guard = store.lock("k2")
    c = store.curves("k2")
    c.execute(
        "create table if not exists manifest(url text primary key, campaign integer, due integer default 0, attempts integer default 0)"
    )
    c.execute("create index if not exists ready on manifest(campaign,due)")
    step = 0
    while guard:
        try:
            source = json.loads((DATA / "prefetch.json").read_bytes())
            if not store.writable() or source["state"] in (
                "Cooling down",
                "Storage pause",
            ):
                store.report(c, "k2", "Yielding to survey")
                time.sleep(60)
                continue
            group = CAMPAIGNS[step % len(CAMPAIGNS)]
            step += 1
            if not c.execute(
                "select 1 from manifest where campaign=? limit 1", (group,)
            ).fetchone():
                urls = manifest(group)
                with c:
                    c.executemany(
                        "insert or ignore into manifest(url,campaign) values(?,?)",
                        ((url, group) for url in urls),
                    )
                time.sleep(2)
            row = c.execute(
                "select url,attempts from manifest where campaign=? and due<=unixepoch() order by due,rowid limit 1",
                (group,),
            ).fetchone()
            if not row:
                time.sleep(10)
                continue
            url, attempts = row
            try:
                raw, _ = request(url)
                meta, _ = unpack(url, raw)
                store.retain(c, "k2", url.split("/")[-1], raw, url)
            except Exception:
                with c:
                    c.execute(
                        "update manifest set attempts=attempts+1,due=unixepoch()+? where url=?",
                        (min(86400, 600 * 2 ** min(attempts, 8)), url),
                    )
                raise
            with c:
                c.execute(
                    "update manifest set due=9223372036854775807 where url=?", (url,)
                )
            store.report(c, "k2", "Receiving", latest=meta)
            time.sleep(24)
        except Exception as exc:
            traceback.print_exc()
            store.report(c, "k2", "Retrying", error=str(exc)[:160])
            hint = (
                exc.headers.get("Retry-After", "") if isinstance(exc, HTTPError) else ""
            )
            time.sleep(max(120, int(hint) if hint.isdigit() else 0))


if __name__ == "__main__":
    main()
