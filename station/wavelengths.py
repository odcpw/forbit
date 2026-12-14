"""Public multiwavelength archive readers. Discovery measurements only, never a veto or promotion."""

import csv
import io
import math
import re
from collections import defaultdict
from urllib.parse import urlencode
from urllib.error import HTTPError

import numpy as np
from astropy.io import fits
from astropy.io.votable import parse_single_table
from astropy.wcs import WCS
from scipy.spatial import cKDTree

HEA = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
LOFAR = "https://vo.astron.nl/tap/sync"
VIZ = "https://vizier.idia.ac.za/viz-bin/asu-tsv"
VIZ_ALTERNATE = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
PS = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
S3 = "https://desidata.s3.amazonaws.com/"
PREFIX = "dr1/spectro/redux/iron/healpix/main/"
DESI = S3 + PREFIX
PIC = "https://webdav-hdfs.pic.es/data/public/DESI/DR1/spectro/redux/iron/healpix/main/"
SIA = "https://irsa.ipac.caltech.edu/SIA"
MAX_ROWS = 1500
# Service, table, fields (identifier, position, measurements), field radius in degrees.
TAP = {
    "eROSITA": (HEA, "erass1main", "name,ra,dec,b1_flux,b1_flux_error", 0.65),
    "Chandra": (HEA, "csc", "name,ra,dec,significance,b_flux_ap", 0.38),
    "XMM-Newton": (HEA, "xmmssc", "name,ra,dec,srcid,ep_flux,ep_flux_error", 0.38),
    "NVSS": (HEA, "nvss", "name,ra,dec,flux_20_cm,flux_20_cm_error", 0.65),
    "LoTSS DR3": (
        LOFAR,
        "lotss_dr3.main_sources",
        "source_name,ra,dec,total_flux,e_total_flux,majax",
        0.32,
    ),
}
VIZIER = {
    "Gaia DR3": (
        "I/355/gaiadr3",
        "Source,RA_ICRS,DE_ICRS,e_RA_ICRS,e_DE_ICRS,pmRA,pmDE,e_pmRA,e_pmDE,Gmag",
        0.04,
    ),
    "GALEX": (
        "II/335/galex_ais",
        "objid,RAJ2000,DEJ2000,FUVmag,e_FUVmag,NUVmag,e_NUVmag,Fafl,Nafl",
        0.14,
    ),
    "ATLAS variables": (
        "J/AJ/156/241/table4",
        "ATOID,RAJ2000,DEJ2000,fp-period,ls-Pday,Class",
        0.38,
    ),
    "VLASS": (
        "J/ApJS/255/30/comp",
        "CompName,RAJ2000,DEJ2000,Ftot,e_Ftot,DupFlag,QualFlag",
        0.38,
    ),
}
PS_COLS = (
    "objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag,qualityFlag,epochMean,raMeanErr,decMeanErr,"
    + ",".join(k + "MeanPSFMagErr" for k in "grizy")
)
# Exploratory angular gates in arcseconds. They are not catalogue uncertainties.
RADII = {
    "Gaia DR3": 1.5,
    "GALEX": 3,
    "Pan-STARRS": 1.5,
    "ATLAS variables": 3,
    "VLASS": 2,
    "LoTSS DR3": 3,
    "NVSS": 10,
    "Chandra": 2,
    "XMM-Newton": 5,
    "eROSITA": 10,
    "DESI": 1.5,
    "target": 1.5,
}


def scalar(val):
    if np.ma.is_masked(val) or val is None:
        return None
    if isinstance(val, bytes):
        val = val.decode()
    if isinstance(val, (np.integer, int)):
        return int(val)
    if isinstance(val, (np.floating, float)):
        return float(val) if math.isfinite(val) else None
    return str(val).strip() or None


def source(key, ra, dec, **measures):
    ra, dec = float(ra), float(dec)
    if not key or not (0 <= ra < 360 and -90 <= dec <= 90):
        raise ValueError("Bad source coordinates or identity")
    return dict(
        id=str(key).strip(),
        ra=ra,
        dec=dec,
        data={k: scalar(v) for k, v in measures.items()},
    )


def csv_rows(raw, fields):
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    if not set(fields.split(",")).issubset(reader.fieldnames or []):
        raise ValueError("Unexpected archive columns")
    for row in reader:
        if None in row or None in row.values():
            raise ValueError("Partial archive row")
        yield row


def xyz(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)], axis=-1)


def vectors(rows):
    return xyz([s["ra"] for s in rows], [s["dec"] for s in rows])


class TableUnavailable(ValueError):
    """A mirror returned a successful HTTP status without a usable table."""


def catalogue(name, ra, dec, fetch, mirror=VIZ, footprint=None):
    limit = 20001 if name == "Gaia DR3" else MAX_ROWS + 1
    unit = {}
    if name in TAP:
        ep, table, fields, radius = TAP[name]
        query = f"SELECT TOP {limit} {fields} FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{radius}))"
        raw = fetch(
            ep + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", QUERY=query))
        )
        if re.search(rb"QUERY_STATUS[^>]*(ERROR|OVERFLOW)", raw, re.I):
            raise ValueError("TAP error or overflow")
        result = parse_single_table(io.BytesIO(raw)).to_table()
        columns = fields.split(",")
        if [s.lower() for s in result.colnames] != columns:
            raise ValueError("TAP schema changed")
        unit = {k: str(result[v].unit or "") for k, v in zip(columns, result.colnames)}
        rows = [dict(zip(columns, t)) for t in result]
    elif name in VIZIER:
        table, fields, radius = VIZIER[name]
        if name == "Gaia DR3" and footprint:
            radius = footprint
        addr = (
            mirror
            + "?"
            + urlencode(
                {
                    "-source": table,
                    "-c": f"{ra:.7f} {dec:+.7f}",
                    "-c.rs": round(radius * 3600),
                    "-out": fields,
                    "-out.max": limit,
                    **({"Gmag": "<=18.5"} if name == "Gaia DR3" else {}),
                }
            )
        )
        txt = fetch(addr).decode("utf-8")
        if "#Name: " + table + "\n" not in txt or re.search(
            r"^#(?:INFO\s+)?(?:Error|Warning)", txt, re.M | re.I
        ):
            raise TableUnavailable("VizieR did not confirm the table")
        content = [s for s in txt.splitlines() if s.strip() and not s.startswith("#")]
        columns = fields.split(",")
        rows = []
        if content:
            if (
                len(content) < 3
                or content[0].split("\t") != columns
                or not content[2].startswith("---")
            ):
                raise ValueError("VizieR schema changed")
            unit = dict(zip(columns, content[1].split("\t")))
            for line in content[3:]:
                cells = line.split("\t")
                if len(cells) != len(columns):
                    raise ValueError("Truncated table")
                rows.append(dict(zip(columns, cells)))
    elif name == "Pan-STARRS":
        radius = 0.04
        raw = fetch(
            PS
            + "?"
            + urlencode(
                dict(
                    ra=ra,
                    dec=dec,
                    radius=radius,
                    columns="[" + PS_COLS + "]",
                    pagesize=limit,
                )
            )
        )
        columns = PS_COLS.split(",")
        rows = list(csv_rows(raw, PS_COLS))
        unit = {k: "mag" for k in columns if k.endswith("Mag")}
    else:
        raise KeyError(name)
    selected = []
    for row in rows[: limit - 1]:
        if name == "Pan-STARRS":
            if int(row["nDetections"]) < 2:
                continue
            for k in columns[4:9]:
                if not math.isfinite(float(row[k])) or float(row[k]) <= -900:
                    row[k] = None
        if name == "Gaia DR3" and not (0 < float(row["Gmag"]) <= 18.5):
            raise ValueError("Unfiltered Gaia response")
        selected.append(
            source(
                scalar(row[columns[0]]),
                row[columns[1]],
                row[columns[2]],
                **{k: row[k] for k in columns[3:]},
            )
        )
    if selected and np.any(
        np.linalg.norm(vectors(selected) - xyz(ra, dec), axis=1)
        > np.radians(radius + 1 / 3600)
    ):
        raise ValueError("Returned source outside query footprint")
    return dict(
        rows=selected,
        units=unit,
        received=len(rows),
        capped=len(rows) >= limit,
        radius=radius,
        ra=ra,
        dec=dec,
    )


def desi(field, fetch):
    """Public redrock classifications and redshifts, not the underlying pixel spectra."""
    program, pixel = field.split("/")
    p = int(pixel)
    if program not in ("bright", "dark") or not 0 <= p < 49152:
        raise ValueError("Invalid DESI field")
    url = f"{DESI}{program}/{p // 100}/{p}/redrock-main-{program}-{p}.fits"
    try:
        raw = fetch(url, 16_000_000)
    except (HTTPError, TimeoutError) as error:
        if isinstance(error, HTTPError) and (
            error.code not in (500, 502, 503, 504) or error.headers.get("Retry-After")
        ):
            raise
        raw = fetch(url.replace(DESI, PIC), 16_000_000)
    with fits.open(io.BytesIO(raw), memmap=False) as h:
        meta = h[0].header
        if (
            meta["HPXPIXEL"],
            meta["HPXNSIDE"],
            str(meta["HPXNEST"]),
            meta["SURVEY"],
            meta["PROGRAM"],
        ) != (p, 64, "True", "main", program):
            raise ValueError("Wrong DESI file")
        for hd in h:
            if "CHECKSUM" in hd.header and hd.verify_checksum() != 1:
                raise ValueError("Failed FITS checksum")
        z, f = h["REDSHIFTS"].data, h["FIBERMAP"].data
        if (
            not len(z)
            or not np.array_equal(z["TARGETID"], f["TARGETID"])
            or len(np.unique(z["TARGETID"])) != len(z)
        ):
            raise ValueError("Unpaired DESI rows")
        dates = defaultdict(set)
        for item in h["EXP_FIBERMAP"].data:
            if not item["FIBERSTATUS"] and 50000 < item["MJD"] < 70000:
                dates[int(item["TARGETID"])].add(float(item["MJD"]))
        rows = []
        for i in range(len(z)):
            if (
                f["OBJTYPE"][i].strip() != "TGT"
                or f["COADD_FIBERSTATUS"][i] != 0
                or z["ZWARN"][i] != 0
            ):
                continue
            if (
                not np.isfinite(z["Z"][i])
                or not np.isfinite(z["ZERR"][i])
                or z["ZERR"][i] <= 0
            ):
                continue
            rows.append(
                source(
                    z["TARGETID"][i],
                    f["TARGET_RA"][i],
                    f["TARGET_DEC"][i],
                    **{
                        k: f[k][i]
                        for k in (
                            "REF_EPOCH",
                            "PMRA",
                            "PMDEC",
                            "FLUX_G",
                            "FLUX_R",
                            "FLUX_Z",
                            "FLUX_IVAR_G",
                            "FLUX_IVAR_R",
                            "FLUX_IVAR_Z",
                            "MASKBITS",
                        )
                        if k in f.names
                    },
                    **{
                        k: z[k][i]
                        for k in ("SPECTYPE", "SUBTYPE", "Z", "ZERR", "DELTACHI2")
                    },
                )
            )
            rows[-1]["spectroscopy_mjd"] = sorted(dates[int(z["TARGETID"][i])])
        if not rows:
            raise ValueError("No usable DESI objects")
        x, y, d = np.mean(vectors(rows), axis=0)
        return dict(
            ra=float(np.degrees(np.arctan2(y, x)) % 360),
            dec=float(np.degrees(np.arctan2(d, np.hypot(x, y)))),
            rows=rows,
            program=program,
            pixel=p,
            received=len(z),
            capped=False,
        )


def spherex(ra, dec, collection, band, fetch):
    """One native-band measurement. No spectral decomposition or feature inference."""
    if collection not in ("spherex_dr1", "spherex_qr3"):
        raise ValueError("Unsupported release")
    url = (
        SIA
        + "?"
        + urlencode(
            dict(
                COLLECTION=collection,
                POS=f"circle {ra:.7f} {dec:.7f} 0.001",
                BAND=str(band * 1e-6),
            )
        )
    )
    table = parse_single_table(io.BytesIO(fetch(url))).to_table(use_names_over_ids=True)
    images = [
        {
            k: scalar(row[k])
            for k in ("access_url", "t_min", "obs_id", "em_min", "em_max")
        }
        for row in table
    ]
    valid = [
        s
        for s in images
        if re.fullmatch(
            r"https://irsa\.ipac\.caltech\.edu/ibe/data/spherex/"
            + collection[8:]
            + r"/level2/[a-zA-Z0-9_./-]+\.fits",
            s["access_url"],
        )
        and ".." not in s["access_url"]
        and float(s["em_min"]) <= band * 1e-6 <= float(s["em_max"])
    ]
    if not valid:
        return dict(rows=[], received=0, release=collection, reason="No covering image")
    img = max(valid, key=lambda v: float(v["t_min"]))
    addr = img["access_url"] + f"?center={ra:.7f},{dec:.7f}&size=0.031"
    raw = fetch(addr, 8_000_000)
    with fits.open(io.BytesIO(raw), memmap=False) as h:
        header = h["IMAGE"].header
        if (
            header["BUNIT"] != "MJy / sr"
            or h["VARIANCE"].header["BUNIT"] != "MJy2 / sr2"
            or h["ZODI"].header["BUNIT"] != "MJy / sr"
        ):
            raise ValueError("Unexpected SPHEREx units")
        im, flags, var, bg = [h[k].data for k in ("IMAGE", "FLAGS", "VARIANCE", "ZODI")]
        if im.ndim != 2 or not all(v.shape == im.shape for v in (flags, var, bg)):
            raise ValueError("Unaligned image planes")
        sky_wcs = WCS(header, fobj=h)
        x, y = sky_wcs.all_world2pix([[ra, dec]], 0)[0]
        if not (7 <= x < im.shape[1] - 7 and 7 <= y < im.shape[0] - 7):
            raise ValueError("Target too close to cutout edge")
        # The alternate WCS indexes detector pixels directly. Never apply sky SIP to it.
        wavehead = header.copy()
        for k in list(wavehead):
            if re.match(r"^(A|B|AP|BP)_", k):
                del wavehead[k]
        alt = WCS(wavehead, fobj=h, key="W")
        wave, width = alt.wcs_pix2world([[x, y]], 0)[0]
        if list(alt.world_axis_units) != ["um", "um"] or not (
            0.7 < wave < 5.2 and 0 < width < 1
        ):
            raise ValueError("Missing spectral coordinates")
        yy, xx = np.indices(im.shape)
        d = np.hypot(xx - x, yy - y)
        flux = im.astype(float) - bg
        ok = np.isfinite(flux) & np.isfinite(var) & (var > 0)
        aperture = d <= 1.6
        sky = (d >= 4) & (d < 7) & (flags == 0) & ok
        info = dict(
            release=collection,
            obs=img["obs_id"],
            mjd=float(img["t_min"]),
            wavelength_um=float(wave),
            bandwidth_um=float(width),
            flags=int(np.bitwise_or.reduce(flags[aperture])),
            sky_pixels=int(sky.sum()),
        )
        # SOURCE bit 21 is expected at a catalogued target. Reject all other flagged pixels.
        if (
            sky.sum() < 18
            or not (ok[aperture] & ((flags[aperture] & ~(1 << 21)) == 0)).all()
        ):
            return dict(
                **info,
                rows=[],
                received=1,
                reason="Masked aperture or insufficient clean sky",
            )
        zero = np.median(flux[sky])
        scatter = 1.4826 * np.median(abs(flux[sky] - zero))
        sky &= abs(flux - zero) <= 4 * np.maximum(scatter, np.sqrt(var))
        if sky.sum() < 18:
            return dict(
                **info, rows=[], received=1, reason="Contaminated local background"
            )
        weight = 1 / var[sky].astype(float)
        zero = np.average(flux[sky], weights=weight)
        sky_var = (
            max(
                1.0, float(np.sum(weight * (flux[sky] - zero) ** 2) / (len(weight) - 1))
            )
            / weight.sum()
        )
        directions = xyz(
            *sky_wcs.all_pix2world(
                [[x - 0.5, y], [x + 0.5, y], [x, y - 0.5], [x, y + 0.5]], 0
            ).T
        )
        area = np.linalg.norm(
            np.cross(directions[1] - directions[0], directions[3] - directions[2])
        )
        if not 1.0e-11 < area < 1.0e-8:
            raise ValueError("Invalid sky pixel area")
        # Integrate the aperture rather than biasing bright pixels down by
        # inverse variance. Account for shared sky error across all pixels.
        scale = 1e9 * area
        aperture_error = scale * math.sqrt(
            float(var[aperture].sum()) + int(aperture.sum()) ** 2 * sky_var
        )
        result = source(
            img["obs_id"],
            ra,
            dec,
            mean_contrast_mjy_sr=np.mean(flux[aperture]) - zero,
            aperture_mjy=scale * (flux[aperture] - zero).sum(),
            error_mjy=aperture_error,
            local_scatter_mjy_sr=1.4826 * np.median(np.abs(flux[sky] - zero)),
            pixels=int(aperture.sum()),
        )
        return dict(
            **info,
            rows=[result],
            received=1,
            units={
                "mean_contrast_mjy_sr": "MJy/sr",
                "local_scatter_mjy_sr": "MJy/sr",
                "aperture_mjy": "mJy",
                "error_mjy": "mJy",
            },
        )


# Approximate survey epochs (Julian year), epoch uncertainty (yr) and
# per-axis registration floors (arcsec). These are explicit working priors.
ASTROMETRY = {
    "DESI": (2015.5, 3, 0.13),
    "Gaia DR3": (2016, 0, 0.025),
    "Pan-STARRS": (2012, 2, 0.12),
    "GALEX": (2007, 5, 0.75),
    "ATLAS variables": (2016, 2, 0.6),
    "VLASS": (2018, 2, 0.4),
    "LoTSS DR3": (2018, 5, 0.6),
    "Chandra": (2010, 12, 0.5),
    "NVSS": (1995, 2, 3.5),
    "XMM-Newton": (2012, 12, 1.6),
    "eROSITA": (2020, 1, 3.5),
    "target": (2016, 6, 0.45),
}
RAD = math.pi / 648000


def astrometry(name, row):
    data = row["data"]

    def read(k):
        try:
            x = float(data[k])
            return x if math.isfinite(x) else None
        except (KeyError, ValueError, TypeError):
            return None

    year, window, sigma = ASTROMETRY[name]
    pm = None
    if name == "Gaia DR3":
        sigma = math.hypot(
            sigma, max(read("e_RA_ICRS") or 0, read("e_DE_ICRS") or 0) / 1000
        )
        a, b = read("pmRA"), read("pmDE")
        if a is not None and b is not None:
            pm = [
                a / 1000,
                b / 1000,
                max(read("e_pmRA") or 1, read("e_pmDE") or 1) / 1000,
            ]
    elif name == "DESI" and 1990 < (read("REF_EPOCH") or 0) < 2030:
        year, window = read("REF_EPOCH"), 0
        a, b = read("PMRA"), read("PMDEC")
        if a is not None and b is not None and (a or b):
            pm = [a / 1000, b / 1000, 0.01]
    elif name == "Pan-STARRS" and 50000 < (read("epochMean") or 0) < 65000:
        year, window = 2000 + (read("epochMean") - 51544.5) / 365.25, 0
    return year, window, sigma, pm


def links(left, right, rows, others, coords, trees, metadata, radius):
    """Local Gaussian association vs a Poisson sky with 1:1 prior odds.
    Sum over alternative counterparts in both directions including unmatched.
    The joint screen uses the smaller of the two conditional probabilities.
    """
    # Include the full possible proper-motion displacement before gating.
    lm, rm = metadata[left], metadata[right]
    speed = max(
        (math.hypot(*v[3][:2]) for vs in (lm, rm) for v in vs if v[3]), default=0.0
    )
    years = [v[0] for vs in (lm, rm) for v in vs]
    radius_search = radius + speed * (max(years) - min(years))
    candidates = trees[left].sparse_distance_matrix(
        trees[right], radius_search * RAD, output_type="coo_matrix"
    )
    edges = []
    a_tot, b_tot = {}, {}
    for a, b, chord in zip(candidates.row, candidates.col, candidates.data):
        a, b = int(a), int(b)
        y1, t1, s1, p1 = lm[a]
        y2, t2, s2, p2 = rm[b]
        # Prefer the Gaia motion, then the motion with lower uncertainty.
        pm = min((p for p in (p1, p2) if p), key=lambda p: p[2], default=None)
        u, v = coords[left][a], coords[right][b]
        dt = y2 - y1
        if pm:
            ra = math.radians(rows[a]["ra"])
            east = np.array([-math.sin(ra), math.cos(ra), 0])
            u = u + dt * RAD * (east * pm[0] + np.cross(u, east) * pm[1])
            u = u / np.linalg.norm(u)
        sep = np.linalg.norm(u - v) / RAD
        if sep > radius:
            continue
        sigma2 = s1 * s1 + s2 * s2 + (dt * (pm[2] if pm else 0.035)) ** 2
        sigma2 += (t1 * t1 + t2 * t2) * (math.hypot(*pm[:2]) if pm else 0.035) ** 2
        # Use the denser local neighbourhood. A pseudocount prevents
        # isolated sources from acquiring infinite odds in sparse cones.
        density = (
            1
            + max(
                trees[k].query_ball_point(pos, 60 * RAD, return_length=True)
                for k, pos in ((left, coords[left][a]), (right, v))
            )
        ) / (math.pi * 60**2)
        odds = math.exp(-0.5 * sep**2 / sigma2) / (2 * math.pi * sigma2 * density)
        for total, key in ((a_tot, a), (b_tot, b)):
            total.setdefault(key, []).append(odds)
        edges.append(
            dict(
                a=a,
                b=b,
                arcsec=round(float(sep), 4),
                native_arcsec=round(float(chord / RAD), 4),
                years=[y1, y2],
                motion=pm,
                sigma=math.sqrt(sigma2),
                density=density,
                odds=odds,
            )
        )
    found = {}
    for p in sorted(edges, key=lambda x: (x["arcsec"], x["b"])):
        a, b = p["a"], p["b"]
        p["posterior"] = p["odds"] / (1 + max(sum(a_tot[a]), sum(b_tot[b])))
        p["ambiguous"] = len(a_tot[a]) > 1 or len(b_tot[b]) > 1
        found.setdefault(a, p)
    return [found[j] for j in sorted(found)]


def associations(groups):
    """Pairwise sky coincidences and displaced controls, not evidence of physical identity."""
    # Keep targets and DESI on the left, followed by increasing cone size.
    # This makes the counts stable across a service restart.
    coords = {
        name: vectors(block["rows"])
        for name, block in sorted(
            groups.items(), key=lambda v: (v[1].get("radius", 0), v[0])
        )
        if name in RADII and block["rows"]
    }
    trees = {name: cKDTree(p) for name, p in coords.items()}
    metadata = {k: [astrometry(k, r) for r in groups[k]["rows"]] for k in coords}
    summary = []
    for i, left in enumerate(coords):
        for right in list(coords)[i + 1 :]:
            rows = groups[left]["rows"]
            radius = max(RADII[left], RADII[right])
            limit = 2 * math.sin(math.radians(radius / 3600) / 2)
            dist, ix = trees[right].query(coords[left], k=2, distance_upper_bound=limit)
            hits = np.flatnonzero(np.isfinite(dist[:, 0]))
            # Offset the left catalogue by a fixed angular distance in its local tangent frame.
            # Only compare controls with the same query window, never interpret as an FAP.
            ra = np.deg2rad([v["ra"] for v in rows])
            east = np.stack([-np.sin(ra), np.cos(ra), np.zeros_like(ra)], axis=-1)
            north = np.cross(coords[left], east)
            offset = math.radians(45 / 3600)
            # Only count controls where all four offsets (and their matches)
            # fall inside the downloaded cone. Survey gaps can still affect them.
            window = groups[right]
            eligible = np.zeros(len(rows), dtype=bool)
            if "radius" in window and not window.get("capped"):
                center = xyz(window["ra"], window["dec"])
                interior = math.radians(window["radius"] - (45 + radius) / 3600)
                eligible = np.linalg.norm(coords[left] - center, axis=1) < 2 * math.sin(
                    interior / 2
                )
            control = []
            for axis in (east, -east, north, -north):
                moved = coords[left] * math.cos(offset) + axis * math.sin(offset)
                d, _ = trees[right].query(moved, distance_upper_bound=limit)
                control.append(int((eligible & np.isfinite(d)).sum()))
            pairs = links(
                left,
                right,
                rows,
                groups[right]["rows"],
                coords,
                trees,
                metadata,
                radius,
            )
            # Controls remain the native-coordinate counts, not posterior matches.
            summary.append(
                dict(
                    left=left,
                    right=right,
                    radius=radius,
                    shifted=control,
                    tested=int(eligible.sum()),
                    centered=int(eligible[hits].sum()),
                    count=len(pairs),
                    pairs=pairs,
                    capped=bool(
                        groups[left].get("capped") or groups[right].get("capped")
                    ),
                )
            )
    return summary


def neowise(ra, dec, fetch):
    """Unresolved W1/W2 photometry near a seed, not an identity claim."""
    fields = "mjd,ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro,qual_frame,qi_fact,cc_flags,ph_qual"
    projection = fields.replace(",qual_frame", ", qual_frame")
    query = f"SELECT TOP 5000 {projection} FROM neowiser_p1bs_psd WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.8f},{dec:.8f},0.00100000))"
    url = "https://irsa.ipac.caltech.edu/TAP/sync?" + urlencode(
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)
    )
    data = list(csv_rows(fetch(url), fields))
    clean = []
    center = xyz(ra, dec)
    for row in data:
        if (
            row["cc_flags"][:2] != "00"
            or float(row["qual_frame"] or 0) < 5
            or float(row["qi_fact"] or 0) < 0.9
        ):
            continue
        pos = xyz(float(row["ra"]), float(row["dec"]))
        if np.linalg.norm(pos - center) > 1.5 * RAD:
            continue
        d = {"mjd": float(row["mjd"])}
        if not 56000 < d["mjd"] < 61000:
            continue
        for j, band in enumerate(("w1", "w2")):
            flag = row["ph_qual"][j : j + 1]
            if flag not in ("A", "U") or not row[band + "mpro"]:
                continue
            value = float(row[band + "mpro"])
            if not 3 < value < 23:
                continue
            sigma = float(row[band + "sigmpro"] or 0)
            if flag == "A" and not 0 < sigma < 0.2:
                continue
            d[band + "mpro"] = value
            d[band + "sigmpro"] = sigma if flag == "A" else None
        if len(d) == 1:
            continue
        clean.append(source(row["mjd"], row["ra"], row["dec"], **d))
    return dict(
        rows=clean,
        received=len(data),
        capped=len(data) >= 5000,
        units={"mjd": "d", "w1mpro": "Vega mag", "w2mpro": "Vega mag"},
    )
