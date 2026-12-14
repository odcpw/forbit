"""Public multiwavelength archive readers. Discovery measurements only, never a veto or promotion."""

import csv
import io
import math
import re
from urllib.parse import urlencode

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
DESI = "https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/main/"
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
    "GALEX": ("II/335/galex_ais", "objid,RAJ2000,DEJ2000,FUVmag,NUVmag", 0.14),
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
PS_COLS = "objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag,qualityFlag"
# Exploratory angular gates in arcseconds. They are not catalogue uncertainties.
RADII = {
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


def catalogue(name, ra, dec, fetch, mirror=VIZ):
    limit = MAX_ROWS + 1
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
        radius = 0.018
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
    for row in rows[:MAX_ROWS]:
        if name == "Pan-STARRS":
            if int(row["nDetections"]) < 2:
                continue
            for k in columns[4:9]:
                if not math.isfinite(float(row[k])) or float(row[k]) <= -900:
                    row[k] = None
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
    raw = fetch(url, 16_000_000)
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
                        k: z[k][i]
                        for k in ("SPECTYPE", "SUBTYPE", "Z", "ZERR", "DELTACHI2")
                    },
                )
            )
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
        x, y = WCS(header, fobj=h).all_world2pix([[ra, dec]], 0)[0]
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
        result = source(
            img["obs_id"],
            ra,
            dec,
            mean_contrast_mjy_sr=np.mean(flux[aperture]) - zero,
            local_scatter_mjy_sr=1.4826 * np.median(np.abs(flux[sky] - zero)),
            pixels=int(aperture.sum()),
        )
        return dict(
            **info,
            rows=[result],
            received=1,
            units={"mean_contrast_mjy_sr": "MJy/sr", "local_scatter_mjy_sr": "MJy/sr"},
        )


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
            pairs = []
            for j in hits:
                k = int(ix[j, 0])
                count = len(trees[left].query_ball_point(coords[right][k], limit))
                pairs.append(
                    dict(
                        a=int(j),
                        b=k,
                        arcsec=round(
                            float(np.degrees(2 * np.arcsin(dist[j, 0] / 2)) * 3600), 4
                        ),
                        ambiguous=bool(np.isfinite(dist[j, 1]) or count > 1),
                    )
                )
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
