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
    from anomalies import number
    from astropy import units as u
    from astropy.coordinates import SkyCoord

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


def simbad_check(rows, gaia):
    """Use the same propagated center for the query, match and operator links."""
    from astropy.coordinates import angular_separation

    if rows is None or not gaia:
        return dict(hold=True, reason="Waiting for SIMBAD and Gaia")
    if len(rows) > 1:
        return dict(hold=True, reason="Multiple SIMBAD counterparts")
    if not rows:
        return dict(hold=False, reason="No entry returned by the SIMBAD mirror in this cone")
    row = rows[0]
    label = str(row.get("otype") or "").strip()
    try:
        j = gaia["j2000"]
        positions = [(float(r["ra"]), float(r["dec"])) for r in (row, j)]
        if any(not (0 <= ra < 360 and -90 <= dec <= 90) for ra, dec in positions):
            raise ValueError("Invalid coordinates")
        offset = (
            math.degrees(
                angular_separation(
                    *(math.radians(x) for pair in positions for x in pair)
                )
            )
            * 3600
        )
    except (KeyError, TypeError, ValueError):
        return dict(hold=True, reason="Missing or invalid J2000 position")
    # Never infer singleness from a main type. No fuzzy or prefix matching.
    normal = label in {"*", "PM*", "HighPM*", "LM*", "Low-Mass*", "low-mass*"}
    if not offset < 2:
        reason = "SIMBAD counterpart outside 2″ at J2000"
    elif not normal:
        reason = "Inspect SIMBAD object type"
    else:
        reason = "Positional match with a stellar label"
    return dict(
        hold=not (normal and offset < 2),
        reason=reason,
        offset_arcsec=round(offset, 5),
        otype=label,
        main_id=row.get("main_id"),
    )


def simbad_flags(rows, gaia):
    return simbad_check(rows, gaia)["hold"]


def init(c):
    c.execute("""create table if not exists lab_crosscheck(
        kic text primary key, identity text, due real, doc text)""")


def targets(c):
    for k, gaia, ra, dec, near in c.execute("""
       select distinct s.kic,a.gaia,r.ra,r.dec,e.doc from statistics s
       join records r using(id) join coverage a using(kic)
       left join enrich e on e.kic=s.kic where r.review=1 and r.source='kepler'
       order by case when a.bucket in ('outside2','gap2') then 0 else 1 end,
                s.kic""").fetchall():
        ids = [
            row["tic"]
            for row in (json.loads(near)["tic"] if near else [])
            if row["arcsec"] < 2
        ]
        yield dict(kic=k, gaia=gaia, ra=ra, dec=dec, tic=ids)


@lru_cache(maxsize=1)
def community_rows(blob):
    """Validate the shared ExoFOP snapshot before either consumer can use it."""
    rows = list(csv.DictReader(io.StringIO(blob.decode("utf-8-sig"))))
    for r in rows:
        if (
            None in r
            or None in r.values()
            or not (r.get("TIC ID") or "").isdigit()
            or not (r.get("CTOI") or "").strip()
            or not 0 <= float(r.get("RA", "")) < 360
            or not -90 <= float(r.get("Dec", "")) <= 90
            or not math.isfinite(float(r.get("Period (days)", "missing") or 0))
        ):
            raise ValueError("Incomplete community catalogue")
    if len(rows) < 1000:
        raise ValueError("Sparse community catalogue")
    return rows


@lru_cache(maxsize=1)
def community(blob):
    return {r["TIC ID"] for r in community_rows(blob)}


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
        return vsx(
            lab.fetch(refs, url, WEEK, validate=lambda data: vsx(data, target)), target
        )
    if name == "ExoFOP":
        ids = community(lab.fetch(refs, CTOI, WEEK, validate=community_rows))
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
                if name == "Gaia" and value["j2000"] != records.get(name, {}).get(
                    "value", {}
                ).get("j2000"):
                    # Dependent cones must be centered on this same Gaia solution.
                    for survey in ("SIMBAD", "VSX"):
                        records.pop(survey, None)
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


def links(t, gaia=None):
    k = t["kic"]
    position = gaia["j2000"] if gaia else t
    coord = f"{position['ra']:.8f} {position['dec']:+.8f}"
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
    import field_catalogue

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
    field = field_catalogue.check(c, dict(target, period=ev["period"]), radius=60)
    holds = []
    if reason := field_catalogue.hold(field):
        holds.append(reason)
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
    gaia = values.get("Gaia")
    sim = simbad_check(values["SIMBAD"], gaia) if "SIMBAD" in values else None
    if sim and sim["hold"]:
        holds.append(sim["reason"])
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
        local_catalogue=field,
        records=records,
        searches=links(target, gaia),
        simbad=sim,
        shape=shape,
        offsets=offsets,
        history=history,
        holds=holds,
        status="Hold" if holds else "Internal shortlist",
    )
