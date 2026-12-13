"""Targeted Kepler cross-checks. A missing catalogue never counts as an empty match."""

import csv
import io
import json
import math
import re
import time
from datetime import datetime
from functools import lru_cache
from urllib.parse import urlencode

from common import DATA, HERE, fb, utc
from transit_check import vsx

CTOI = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"
WEEK = 7 * 86400
# Effective coordinate date measured from the v1.0 KBONUS-BKG source catalogue
# against Gaia DR3. EQUINOX is not an observation date. Ignore FITS PM values.
KBONUS_EPOCH = 2011.3558


def identity(t):
    return fb.identity(dict(target=t, epoch=KBONUS_EPOCH, protocol=2))


def gaia_match(row, target):
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from anomalies import number

    ra, dec, epoch, pmra, pmdec, ruwe = [
        number(row, k) for k in ("ra", "dec", "ref_epoch", "pmra", "pmdec", "ruwe")
    ]
    if not (0 <= ra < 360 and -90 <= dec <= 90 and epoch == 2016.0 and ruwe > 0):
        raise ValueError("Invalid DR3 coordinates")
    pos = SkyCoord(ra, dec, unit="deg")
    origin = SkyCoord(target["ra"], target["dec"], unit="deg")

    def at(year):
        return pos.spherical_offsets_by(
            (year - epoch) * pmra * u.mas, (year - epoch) * pmdec * u.mas
        )

    offset = at(KBONUS_EPOCH).separation(origin).arcsec
    if not offset < 2:
        raise ValueError("Gaia offset exceeds 2 arcsec after epoch correction")
    j = at(2000.0)
    return dict(
        ruwe=ruwe,
        offset=round(float(offset), 4),
        source_id=row["source_id"],
        raw_offset=round(float(pos.separation(origin).arcsec), 4),
        ref_epoch=epoch,
        pmra_mas_yr=pmra,
        pmdec_mas_yr=pmdec,
        target_epoch=KBONUS_EPOCH,
        j2000=dict(ra=float(j.ra.deg), dec=float(j.dec.deg)),
        stellar={
            key: number(row, key)
            for key in ("mass_flame", "radius_flame", "teff_gspphot")
            if row.get(key)
        },
    )


def simbad_flags(rows, gaia):
    # SIMBAD main types are not certificates of single-star status.
    if len(rows) >= 25 or len(rows) > 1:
        return True
    if not rows:
        return False
    r = rows[0]
    if r.get("otype") not in {"*", "PM*", "HighPM*", "Low-Mass*", "LM*", "low-mass*"}:
        return True
    if not gaia:
        return True
    try:
        j = gaia["j2000"]
        dx = math.remainder(float(r["ra"]) - j["ra"], 360) * math.cos(
            math.radians(j["dec"])
        )
        return not math.hypot(dx, float(r["dec"]) - j["dec"]) * 3600 < 2
    except (KeyError, TypeError, ValueError):
        return True


def init(c):
    c.execute("""create table if not exists lab_crosscheck(
        kic text primary key, identity text, due real, doc text)""")


def targets(c):
    for k, gaia, ra, dec, near in c.execute("""
       select distinct s.kic,a.gaia,r.ra,r.dec,e.doc from statistics s
       join records r using(id) join coverage a using(kic)
       left join enrich e on e.kic=s.kic where r.review=1 and r.source='kepler'
       order by s.kic""").fetchall():
        ids = [
            row["tic"]
            for row in (json.loads(near)["tic"] if near else [])
            if row["arcsec"] < 2
        ]
        yield dict(kic=k, gaia=gaia, ra=ra, dec=dec, tic=ids)


@lru_cache(maxsize=1)
def community(digest):
    path = fb.files({"ctoi": {"sha256": digest}})["ctoi"]
    rows = list(csv.DictReader(io.StringIO(path.read_text(encoding="utf-8-sig"))))
    if len(rows) < 1000 or any(
        None in r
        or not (r["TIC ID"] or "").isdigit()
        or not r["CTOI"]
        or r["Period (days)"] is None
        for r in rows
    ):
        raise ValueError("Incomplete community catalogue")
    return {r["TIC ID"] for r in rows}


def query(name, target, refs, lab):
    if name == "Gaia":
        m = re.fullmatch(r"Gaia DR3 (\d{10,20})", target["gaia"] or "")
        if not m:
            raise ValueError("Missing Gaia DR3 identifier")
        sid = m[1]
        rows = lab.tap(
            refs,
            lab.GAIA,
            """SELECT g.source_id,g.ruwe,g.ra,g.dec,g.ref_epoch,g.pmra,g.pmdec,
            a.mass_flame,a.radius_flame,a.teff_gspphot FROM gaiadr3.gaia_source g
            LEFT OUTER JOIN gaiadr3.astrophysical_parameters a ON g.source_id=a.source_id
            WHERE g.source_id="""
            + sid,
            "source_id ruwe ra dec ref_epoch pmra pmdec",
            WEEK,
        )
        if len(rows) != 1 or rows[0]["source_id"] != sid:
            raise ValueError("Gaia identity unresolved")
        return gaia_match(rows[0], target)
    if name == "SIMBAD":
        return lab.prior(refs, target, 10)["simbad"]
    if name == "VSX":
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode(
            {
                "-source": "B/vsx/vsx",
                "-c": f"{target['ra']:.8f}{target['dec']:+.8f}",
                "-c.rs": 60,
                "-out.max": 50,
                "-out": "Name,Type,Period,Epoch,RAJ2000,DEJ2000",
            }
        )
        return vsx(lab.fetch(refs, url, WEEK), target)
    if name == "ExoFOP":
        lab.fetch(refs, CTOI, WEEK)
        ids = community(refs[-1]["sha256"])
        return sorted(set(target["tic"]) & ids)
    raise ValueError(name)


SOURCES = ("Gaia", "SIMBAD", "VSX", "ExoFOP")


def refresh(c, lab):
    """One background worker, outside the GPU and report paths. Back off per target."""
    for t in targets(c):
        k = t["kic"]
        ident = identity(t)
        cached = c.execute(
            "select due,doc from lab_crosscheck where kic=? and identity=?", (k, ident)
        ).fetchone()
        if cached and cached[0] > time.time():
            continue
        records = json.loads(cached[1]) if cached else {}
        for name in SOURCES:
            if records.get(name, {}).get("expires", 0) > time.time():
                continue
            refs = []
            try:
                position = t
                if name in ("SIMBAD", "VSX"):
                    gaia = records.get("Gaia", {}).get("value")
                    if not gaia:
                        raise ValueError("Waiting for Gaia position")
                    position = dict(t, **gaia["j2000"])
                value = query(name, position, refs, lab)
                expires = (
                    datetime.fromisoformat(refs[-1]["accessed"]).timestamp() + WEEK
                )
                if expires <= time.time():
                    raise ValueError("Stale response")
                records[name] = dict(value=value, source=refs[-1], expires=expires)
            except Exception as exc:
                records[name] = dict(
                    error=str(exc)[:150], attempted=utc(), expires=time.time() + 3600
                )
        due = min(v["expires"] for v in records.values())
        with c:
            c.execute(
                "insert or replace into lab_crosscheck values(?,?,?,?)",
                (k, ident, due, json.dumps(records, allow_nan=False)),
            )
        time.sleep(1)
    return 300


def reports(kic):
    return [
        dict(r, source="report", same=True, arcsec=None)
        for r in json.loads((HERE / "reports.json").read_text())
        if r["kic"] == kic
    ]


def lookup(c, t):
    row = c.execute(
        "select doc from lab_crosscheck where kic=? and identity=?",
        (t["kic"], identity(t)),
    ).fetchone()
    records = json.loads(row[0]) if row else {}
    return {k: v for k, v in records.items() if v["expires"] > time.time()}


def links(t):
    k = t["kic"]
    coord = f"{t['ra']:.7f} {t['dec']:+.7f}"
    names = [f"KIC {k}", t["gaia"], *("TIC " + v for v in t["tic"])]
    ids = " OR ".join(f'"{s}"' for s in names if s)
    return {
        "ExoFOP": "https://exofop.ipac.caltech.edu/tess/target.php?"
        + urlencode({"id": t["tic"][0] if len(t["tic"]) == 1 else coord}),
        "SIMBAD": "https://simbad.cds.unistra.fr/simbad/sim-coo?"
        + urlencode({"Coord": coord, "Radius": 10, "Radius.unit": "arcsec"}),
        "VSX": "https://www.aavso.org/vsx/index.php?"
        + urlencode({"view": "results.get", "coords": coord, "size": 1}),
        "NASA ADS": "https://ui.adsabs.harvard.edu/search/q?"
        + urlencode({"q": "full:(" + ids + ")"}),
        "Web": "https://www.google.com/search?" + urlencode({"q": ids}),
    }


def assess(c, star, quarters):
    """Separate the internal prioritisation screen from all downstream evidence."""
    import morphology

    ev = star["evidence"]
    target = dict(
        kic=star["kic"],
        gaia=star["gaia"],
        ra=star["ra"],
        dec=star["dec"],
        tic=[
            r["tic"] for r in (star.get("near") or {}).get("tic", []) if r["arcsec"] < 2
        ],
    )
    records = lookup(c, target)
    holds = []
    if any(r.get("same") or r.get("ratio") for r in star["links"]):
        holds.append("Same target or period harmonic in a catalog")
    if len(target["tic"]) != 1:
        holds.append("No unique TIC counterpart within 2″")
    for name in SOURCES:
        if "value" not in records.get(name, {}):
            holds.append(f"{name} check missing or expired")
    values = {k: v["value"] for k, v in records.items() if "value" in v}
    if values.get("Gaia", {}).get("ruwe", 0) >= 1.4:
        holds.append("Gaia RUWE ≥ 1.4. Inspect astrometric residuals")
    if values.get("ExoFOP"):
        holds.append("Community TOI on the same TIC")
    if values.get("VSX"):
        holds.append("VSX variable within 60″. Check contamination")
    sim = values.get("SIMBAD", [])
    if simbad_flags(sim, values.get("Gaia")):
        holds.append("Inspect SIMBAD classifications or crowded field")
    offsets = [
        {"quarter": q["quarter"], "offset": q["offset"]}
        for q in quarters
        if q.get("covered")
        and q.get("quarter") is not None
        and q.get("offset") is not None
    ]
    if len({o["quarter"] for o in offsets}) < 2 or any(
        not 0 <= o["offset"] < 2 for o in offsets
    ):
        holds.append(
            "Require at least two distinct quarters and every measured offset below 2″"
        )
    try:
        shape = morphology.measure(ev["run"])
    except (ValueError, KeyError, TypeError, OSError):
        shape = {}
    if not all((shape.get(key) or {}).get("resolved") for key in ("early", "late")):
        holds.append(
            "No secure flat bottom in both windows. Check grazing or unresolved dips"
        )
    if not shape.get("timing"):
        holds.append("No reliable timing uncertainties")
    if shape.get("odd_even_z") is None or not 0 <= shape["odd_even_z"] < 3:
        holds.append("Odd and even depths unresolved or differ by ≥ 3σ")
    if star.get("vetting", {}).get("state") != "clear":
        holds.extend(
            star.get("vetting", {}).get("blockers") or ["Check binary alternatives"]
        )
    visit = c.execute(
        "select digest from visits where kic=?", (target["kic"],)
    ).fetchone()
    history = None
    if visit:
        doc = fb.read(DATA / "watch" / (visit[0] + ".json"))
        if doc["info"].get("run") == ev["run"]:
            history = dict(
                digest=visit[0],
                tests=doc["result"].get("tests", []),
                unresolved=any(
                    s.get("unresolved") for s in doc["result"].get("sectors", [])
                ),
            )
    return dict(
        target=target,
        records=records,
        searches=links(target),
        shape=shape,
        offsets=offsets,
        history=history,
        holds=holds,
        status="Hold" if holds else "Internal shortlist",
    )
