"""Additional instruments, localization diagnostics and short-arc orbit fitting."""

import gzip
import io
import warnings
import zipfile
import re
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.utils import iers
from astropy.time import Time
from astropy.coordinates import Angle, get_body_barycentric, EarthLocation
import astropy.units as u
from scipy.optimize import least_squares
from scipy.ndimage import median_filter
from common import *
import transit

iers.conf.auto_download = False
SITES = "https://minorplanetcenter.net/Extended_Files/obscodes_extended.json.gz"
MPC = "https://data.minorplanetcenter.net/api/get-obs"


def pixel(r, raw):
    # Some Kepler products have CHECKSUM without DATASUM. Include the data and
    # FITS block padding in the ones-complement sum regardless of the latter.
    image = gzip.decompress(raw)
    with fits.open(io.BytesIO(image), memmap=False) as h:
        h.verify("exception")
        for unit in h:
            info = unit.fileinfo()
            x, y = info["hdrLoc"], info["datLoc"] + info["datSpan"]
            s = int(np.frombuffer(image[x:y], dtype=">u4").sum(dtype=np.uint64))
            while s >> 32:
                s = (s >> 32) + (s & 0xFFFFFFFF)
            if y > len(image) or "CHECKSUM" not in unit.header or s != 0xFFFFFFFF:
                raise ValueError("FITS checksum failure")
        if int(h[0].header["KEPLERID"]) != int(r["original_target"]):
            raise ValueError("wrong pixel file")
        d = h[1].data
        quarter = h[0].header["QUARTER"]
        w = WCS(h[2].header)
        x, y = map(float, w.world_to_pixel_values(r["ra"], r["dec"]))
        valid = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
        t, flux = d["TIME"][valid], d["FLUX"][valid].astype(float)
        if h[1].header["BJDREFI"] != 2454833:
            raise ValueError("time origin")
    period, epoch, dur = r["period"], r["epoch"], r["hours"] / 24
    diffs = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        base = np.nanmedian(flux, axis=0)
        for i in np.unique(np.rint((t - epoch) / period)):
            dt = t - epoch - i * period
            left = (dt < -0.85 * dur) & (dt > -min(0.48 * period, 2.5 * dur))
            right = (dt > 0.85 * dur) & (dt < min(0.48 * period, 2.5 * dur))
            inside = abs(dt) < 0.45 * dur
            if min(left.sum(), right.sum(), inside.sum()) >= 2:
                diffs.append(
                    0.5
                    * (
                        np.nanmedian(flux[left], axis=0)
                        + np.nanmedian(flux[right], axis=0)
                    )
                    - np.nanmean(flux[inside], axis=0)
                )
        im = np.nanmedian(diffs, axis=0) if diffs else np.full_like(base, np.nan)

    def values(a):
        return [
            [round(float(v), 4) if np.isfinite(v) else None for v in row] for row in a
        ]

    out = dict(
        quarter=quarter,
        events=len(diffs),
        target=[x, y],
        image=values(base),
        difference=values(im),
        offset=None,
        covered=bool(
            0 <= round(y) < len(base)
            and 0 <= round(x) < len(base[0])
            and np.isfinite(base[round(y), round(x)])
        ),
    )
    if not np.isfinite(im).any():
        return out
    j, i = np.unravel_index(np.nanargmax(im), im.shape)
    v, u1 = np.indices(im.shape)
    a = np.nan_to_num(np.maximum(0, im - np.nanmedian(im))) * (
        (v - j) ** 2 + (u1 - i) ** 2 <= 2
    )
    if a.sum() <= 0:
        return out
    cx, cy = float((u1 * a).sum() / a.sum()), float((v * a).sum() / a.sum())
    ra, dec = w.pixel_to_world_values(cx, cy)
    return dict(
        out,
        centroid=[cx, cy],
        offset=round(
            float(
                np.hypot((ra - r["ra"]) * np.cos(np.deg2rad(dec)), dec - r["dec"])
                * 3600
            ),
            2,
        ),
    )


def tess(r, raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        name = next((n for n in z.namelist() if n.endswith(".fits")), None)
        if name is None:
            raise ValueError("empty cutout archive")
        if z.getinfo(name).file_size > 60 * 2**20:
            raise ValueError("oversized sector")
        with fits.open(io.BytesIO(z.read(name))) as h:
            d = h[1].data
            good = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
            t = d["TIME"][good] + (h[1].header["BJDREFI"] - 2454833)
            im = d["FLUX"][good].astype(float)
            sector = h[0].header["SECTOR"]
            x, y = WCS(h[2].header).world_to_pixel_values(r["ra"], r["dec"])
    yy, xx = np.indices(im.shape[1:])
    rad = np.hypot(xx - x, yy - y)
    if rad.min() > 0.8:
        raise ValueError("target outside cutout")
    f = np.sum(im[:, rad < 1.6], axis=1) - np.sum(rad < 1.6) * np.nanmedian(
        im[:, rad > 3], axis=1
    )
    ok = np.isfinite(f) & (f > 0)
    t, f = t[ok], f[ok]
    if len(f) < 80:
        return {
            "sector": sector,
            "n": 0,
            "reason": "Insufficient positive aperture flux",
        }
    size = min(len(f) // 2, int(1.2 / np.median(np.diff(t)))) | 1
    f = f / median_filter(f, size, mode="nearest")
    arr = np.stack([t, f, np.full_like(f, transit.mad(f)), f, np.full_like(f, sector)])
    rows = transit.events(arr, r["period"], r["hours"] / 24, r["epoch"])
    return dict(transit.estimate(rows), sector=sector, windows=rows, points=len(t))


def sky(r, raw):
    data = raw.decode()
    if "# Flag: 1" not in data and "# Flag: 0" not in data:
        raise ValueError("SkyBoT unavailable")
    found = []
    for row in data.splitlines():
        if row.startswith("#") or not row.strip():
            continue
        col = [x.strip() for x in row.split("|")]
        ra = Angle(col[2], unit="hourangle").degree
        dec = Angle(col[3], unit="deg").degree
        found.append((ra, dec, " ".join(col[:2])))
    matches = []
    for track in r["tracks"]:
        a = track["observations"][0]
        dt = (
            r["frames"][(len(r["frames"]) - 1) // 2]["jd"]
            - r["frames"][a["frame"]]["jd"]
        ) * 24
        nearby = []
        for ra, dec, name in found:
            diff = np.hypot(
                (ra - a["ra"]) * np.cos(np.deg2rad(dec)) * 3600 - track["east"] * dt,
                (dec - a["dec"]) * 3600 - track["north"] * dt,
            )
            if diff <= 5:
                nearby.append(dict(name=name, arcsec=round(float(diff), 3)))
        matches.append(nearby)
    return dict(objects=len(found), matches=matches)


def shape_stats(raw, p, d, e):
    from astropy.timeseries import BoxLeastSquares

    early = raw[4] <= transit.PARAMS["last_training_quarter"]
    harmonic = [
        round(
            float(
                BoxLeastSquares(*a[:3]).compute_stats(p, d, e)[
                    "harmonic_delta_log_likelihood"
                ]
            ),
            3,
        )
        for a in (raw[:, early], raw[:, ~early])
    ]
    rows = transit.events(raw, p, d, e)
    a, b = [transit.estimate([v for v in rows if v["cycle"] % 2 == j]) for j in (0, 1)]
    secondary = transit.estimate(transit.events(raw, p, d, e + p / 2))
    flags = []
    if min(harmonic) > 0:
        flags.append("Smooth variability fits both windows better")
    if (secondary["snr"] or 0) < -5:
        flags.append("Half-cycle brightening")
    if (secondary["snr"] or 0) > 4:
        flags.append("Possible secondary eclipse")
    if (
        a["error"]
        and b["error"]
        and abs(a["depth"] - b["depth"]) > 3 * np.hypot(a["error"], b["error"])
    ):
        flags.append("Alternating depths")
    return dict(
        flags=flags, harmonic=harmonic, secondary=secondary, even=a, odd=b, period=p
    )


def compute(doc, kind, paths, inputs):
    r = dict(doc["result"])
    if kind.endswith("_gpu"):
        s = inputs["gpu"]["best"]
        r.update(period=s["period"], hours=s["duration"] * 24, epoch=s["epoch"])
    if kind == "shape_gpu":
        raw = transit.series(fits.getdata(paths["curve"], 1), "observed")
        return shape_stats(raw, r["period"], r["hours"] / 24, r["epoch"])
    if kind.startswith("pixel"):
        results = []
        for name, path in sorted(paths.items()):
            if not name.startswith("tpf"):
                continue
            k = int(re.search(r"kplr([0-9]+)-", inputs[name]["url"])[1])
            if k not in (int(r["original_target"]), r["kic"]):
                raise ValueError("unrelated star")
            result = pixel(dict(r, original_target=k), path.read_bytes())
            results.append(
                dict(result, kic=k) if k != int(r["original_target"]) else result
            )
        # Prefer on-detector coverage and the largest number of usable events,
        # never the offset, when choosing the image to display.
        primary = max(results, key=lambda x: (x["covered"], x["events"]))
        if len(results) > 1:
            return dict(primary, quarters=results)
        return primary
    if kind.startswith("tess"):
        return tess(r, paths["cut"].read_bytes())
    if kind == "sky":
        return sky(r, paths["cone"].read_bytes())
    raise ValueError(kind)


def shape(c, key, doc, best):
    inputs = {"curve": doc["inputs"]["curve"], "gpu": {"best": best}}
    result = compute(doc, "shape_gpu", fb.files({"curve": inputs["curve"]}), inputs)
    store(c, key, "shape_gpu", result, inputs)
    return result


def check(c, id, kind):
    doc = fb.read(fb.resolve(id))
    r, p = doc["result"], doc["params"]
    inputs = {}
    if kind.endswith("_gpu"):
        gpu = json.loads(
            c.execute(
                "SELECT summary FROM checks WHERE id=? AND kind='gpu'", (id,)
            ).fetchone()[0]
        )
        inputs["gpu"] = {"best": gpu["best"]}
    if kind.startswith("pixel"):
        x = str(int(r["original_target"])).zfill(9)
        prefix = (
            f"https://archive.stsci.edu/missions/kepler/target_pixel_files/{x[:4]}/{x}/"
        )
        item = get(prefix, "text")
        files = sorted(
            set(
                re.findall(
                    r"kplr" + x + r"-[0-9]+_lpd-targ\.fits\.gz",
                    (RAW / item["sha256"]).read_text(),
                )
            )
        )
        if not files:
            raise ValueError("No Kepler target pixels")
        name = next((n for n in files if "2009259160929" in n), files[len(files) // 2])
        inputs.update(directory=item, tpf=get(prefix + name, "kepler_tpf"))
        if r.get("status") == "Needs review" or kind.endswith("_gpu"):
            # Four different spacecraft rolls help detect blending.
            start = files.index(name)
            for i, other in enumerate(files[start + 1 : start + 4]):
                inputs["tpf" + str(i + 1)] = get(prefix + other, "kepler_tpf")
            # Some background extractions also have an independent target aperture.
            if int(x) != r["kic"]:
                from urllib.error import HTTPError

                y = str(r["kic"]).zfill(9)
                other = f"https://archive.stsci.edu/missions/kepler/target_pixel_files/{y[:4]}/{y}/"
                try:
                    direct = get(other, "text")
                except HTTPError as ex:
                    if ex.code != 404:
                        raise
                else:
                    inputs["direct"] = direct
                    fnames = sorted(
                        set(
                            re.findall(
                                r"kplr" + y + r"-[0-9]+_lpd-targ\.fits\.gz",
                                (RAW / direct["sha256"]).read_text(),
                            )
                        )
                    )
                    for i, n in enumerate(fnames[:4]):
                        inputs[f"tpfTarget{i}"] = get(other + n, "kepler_tpf")
    elif kind.startswith("tess"):
        base = "https://mast.stsci.edu/tesscut/api/v0.1/"
        coords = f"ra={r['ra']:.6f}&dec={r['dec']:.6f}"
        sectors = get(base + "sector?" + coords, "text")
        options = json.loads((RAW / sectors["sha256"]).read_bytes())["results"]
        if not options:
            store(
                c, id, kind, dict(n=0, reason="No TESS sector"), dict(sectors=sectors)
            )
            return
        sec = int(options[0]["sector"])
        inputs.update(
            sectors=sectors,
            cut=get(base + f"astrocut?{coords}&x=9&y=9&units=px&sector={sec}", "zip"),
        )
    else:
        jd = r["frames"][(len(r["frames"]) - 1) // 2]["jd"]
        rad = round(p["size"] * 0.71 + 0.04, 2)
        url = f"https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-ep={jd:.6f}&-ra={p['ra']}&-dec={p['dec']}&-rd={rad}&-loc=I41&-mime=text&-output=basic"
        inputs["cone"] = get(url, "text")
    paths = fb.files({k: v for k, v in inputs.items() if k != "gpu"})
    result = compute(doc, kind, paths, inputs)
    store(c, id, kind, result, inputs)
    print(
        kind,
        id[:12],
        result.get("offset", result.get("snr", result.get("objects"))),
        flush=True,
    )


def fit(rows, sites):
    """Topocentric short-arc fit. AU, TDB days, equatorial ICRS axes."""
    rows = sorted(rows, key=lambda row: row["jd"])
    t = Time([a["jd"] for a in rows], format="jd", scale="utc")
    tau = t.tdb.jd - np.median(t.tdb.jd)
    earth = (
        (get_body_barycentric("earth", t) - get_body_barycentric("sun", t))
        .xyz.to_value(u.au)
        .T
    )
    locations = []
    for a in rows:
        s = sites[a["site"]]
        l = np.radians(s["Longitude"])
        locations.append([s["cos"] * np.cos(l), s["cos"] * np.sin(l), s["sin"]])
    loc = EarthLocation.from_geocentric(*(np.array(locations).T * 6378137), unit=u.m)
    obs = earth + loc.get_gcrs(t).cartesian.xyz.to_value(u.au).T
    a, d = np.radians([[v["ra"], v["dec"]] for v in rows]).T
    direction = np.stack([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)], 1)
    east = np.stack([-np.sin(a), np.cos(a), np.zeros_like(d)], 1)
    north = np.cross(direction, east)
    mu = 0.01720209895**2

    def state(x):
        r, v = x[:3], x[3:]

        # RK4 over short arcs, topocentric light-time evaluated twice.
        def acc(r):
            return -mu * r / np.linalg.norm(r, axis=-1, keepdims=True) ** 3

        dt = tau[:, None]
        for _ in range(3):
            n = max(1, int(np.ceil(np.max(np.abs(tau)) / 0.5)))
            h = dt / n
            y, z = r, v
            for __ in range(n):
                k = acc(y)
                m = acc(y + h * z / 2)
                b = acc(y + h * z / 2 + h * h * k / 4)
                c = acc(y + h * z + h * h * m / 2)
                y, z = (
                    y + h * z + h * h * (k + m + b) / 6,
                    z + h * (k + 2 * m + 2 * b + c) / 6,
                )
            delta = y - obs
            dist = np.linalg.norm(delta, axis=1, keepdims=True)
            dt = tau[:, None] - dist / 173.1446327
        return delta / dist

    def residual(x):
        diff = state(x) - direction
        return (
            np.column_stack([(diff * east).sum(1), (diff * north).sum(1)]).ravel()
            * 206264.806
        )

    trials = []
    for rho in (0.7, 1.8, 3.5):
        v, r = np.polyfit(tau, obs + rho * direction, 1)
        sol = least_squares(
            residual, np.r_[r, v], max_nfev=60, x_scale=[1] * 3 + [0.01] * 3
        )
        r, v = sol.x[:3], sol.x[3:]
        dist = np.linalg.norm(r)
        h = np.cross(r, v)
        e = np.linalg.norm(np.cross(v, h) / mu - r / dist)
        denom = 2 / dist - v @ v / mu
        sma = round(float(1 / denom), 5) if abs(denom) > 1e-12 else None
        rms = np.sqrt(np.sum(sol.fun**2) / len(rows))
        trials.append(
            dict(
                rms=round(float(rms), 4),
                au=sma,
                ecc=round(float(e), 5),
                state=sol.x.tolist(),
                converged=bool(sol.success),
            )
        )
    best = min(trials, key=lambda x: x["rms"])
    return dict(
        nights=len(set(t.isot.astype("U10"))),
        positions=len(rows),
        jd=float(np.median(t.tdb.jd)),
        span=float(np.ptp(tau)),
        trials=trials,
        best=best,
    )


def measure(doc, idx):
    r = doc["result"]
    return [
        dict(jd=r["frames"][a["frame"]]["jd"], ra=a["ra"], dec=a["dec"], site="I41")
        for a in r["tracks"][idx]["observations"]
    ]


def mpc_control(path, jd, sites):
    out = []
    for line in json.loads(path.read_bytes())[0]["OBS80"].splitlines():
        if len(line) < 80 or line[:5] != "85008" or line[14] not in "CB":
            continue
        if line[15:19] != "2021":
            continue
        site = line[77:80]
        if site not in sites or not sites[site].get("cos") or site == "I41":
            continue
        year, month, day = line[15:32].split()
        date = Time(f"{year}-{month}-{day[:2]}").jd + float(day) % 1
        if 0.6 < abs(date - jd) < 4.5:
            out.append(
                dict(
                    site=site,
                    jd=date,
                    ra=float(Angle(line[32:44], unit="hourangle").degree),
                    dec=float(Angle(line[44:56], unit="deg").degree),
                )
            )
    return out


def associated(a, b):
    if a["matches"] and b["matches"]:
        return a["matches"][0]["name"] == b["matches"][0]["name"]
    x, y = a["observations"][0], b["observations"][0]
    hours = (Time(y["utc"]) - Time(x["utc"])).to_value(u.hour)
    dra = ((y["ra"] - x["ra"] + 180) % 360 - 180) * 3600 * np.cos(np.deg2rad(y["dec"]))
    ddec = (y["dec"] - x["dec"]) * 3600
    return (
        np.hypot(a["east"] - b["east"], a["north"] - b["north"]) < 9
        and np.hypot(
            dra / hours - 0.5 * (a["east"] + b["east"]),
            ddec / hours - 0.5 * (a["north"] + b["north"]),
        )
        < 4
    )


def orbits(c, key):
    doc = fb.read(fb.resolve(key))
    p = doc["params"]
    others = c.execute(
        """SELECT id FROM records WHERE source='ztf' AND tracks>0 AND id!=?
     AND abs(dec-?)<6 AND (abs(ra-?)<18 OR abs(ra-?)>342)""",
        (key, p["dec"], p["ra"], p["ra"]),
    ).fetchall()
    links = []
    for row in others:
        other = fb.read(fb.resolve(row[0]))
        if not 1 <= abs((Time(p["date"]) - Time(other["params"]["date"])).jd) <= 5:
            continue
        for i, a in enumerate(doc["result"]["tracks"]):
            for j, b in enumerate(other["result"]["tracks"]):
                if associated(a, b):
                    links.append(dict(track=i, other=row[0], index=j))
    inputs = {"sites": get(SITES, "text")}
    if key.startswith("60ea4abf0b9e"):
        from urllib.request import Request, urlopen

        payload = {"desigs": ["85008"], "output_format": ["OBS80"]}
        req = Request(
            MPC,
            data=json.dumps(payload).encode(),
            headers={"Content-Type": "application/json"},
            method="GET",
        )
        with urlopen(req, timeout=90) as res:
            raw = res.read(4 * 1024**2)
        if "OBS80" not in json.loads(raw)[0]:
            raise ValueError("MPC reference unavailable")
        import hashlib

        digest = hashlib.sha256(raw).hexdigest()
        atomic_write(RAW / digest, raw)
        inputs["reference"] = dict(sha256=digest, url=MPC, query=payload)
        links.append(dict(track=0, other="MPC 85008", index=0))
    result = orbit_analysis(doc, links, fb.files(inputs))
    store(c, key, "orbits", result, inputs)
    print(key[:12], len(links), "possible links", flush=True)


def orbit_analysis(doc, links, paths):
    sites = json.loads(gzip.decompress(paths["sites"].read_bytes()))
    arc = []
    for link in links:
        rows = measure(doc, link["track"])
        if link["other"] == "MPC 85008":
            rows += mpc_control(paths["reference"], rows[0]["jd"], sites)
        else:
            rows += measure(fb.read(fb.resolve(link["other"])), link["index"])
        if np.ptp([a["jd"] for a in rows]) < 0.4:
            continue
        arc.append(dict(**link, fit=fit(rows, sites), observations=rows))
    return dict(links=links, arcs=arc)
