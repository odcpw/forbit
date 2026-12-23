"""Low-priority follow-up worker. One bounded, resumable queue per archive program."""

import fcntl
import threading
import field_catalogue
import json
import math
import re
import sys
import tempfile
import time
import traceback
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import anomalies as science
import gaia_epochs
import companion_review
import companion_field
import calibration_review
import metrics
import shortlist
import orbit_worker
import tiles
from archive import get, ingest, pointer
from common import archive_budget, DATA, HERE, RAW, ROOT, connect, fb, utc
from lab_review import init, save, source_hashes
from transit_check import compare, vsx

GAIA = "https://gea.esac.esa.int/tap-server/tap/sync?"
IRSA = "https://irsa.ipac.caltech.edu/TAP/sync?"
SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?"
PATROL = "https://asassn-v3.ifa.hawaii.edu/v3/stars/"
ELG = json.loads((HERE / "elg.json").read_bytes())
PRIOR = {r["source_id"]: k for k, r in ELG.items() if "source_id" in r}
BINARY = """SELECT TOP 128 n.source_id,n.period,n.period_error,n.eccentricity,n.significance,
n.semi_major_axis,n.semi_major_axis_error,m.m1,m.m1_lower,m.m2,m.fluxratio_upper,
g.ra,g.dec,n.parallax,n.parallax_error,g.tentative_parallax_bias,g.ipd_frac_multi_peak,
g.blended,s.astro_scanangle_ampl35_over_error FROM gaiadr4.nss_two_body_orbit AS n
LEFT OUTER JOIN gaiadr4.nss_masses AS m ON n.source_id=m.source_id
JOIN gaiadr4.gaia_source AS g ON g.source_id=n.source_id
LEFT OUTER JOIN gaiadr4.spurious_signal AS s ON s.source_id=n.source_id WHERE """
DIPS = """SELECT TOP 128 v.source_id,g.ra,g.dec,v.num_selected_g_fov,v.median_mag_g_fov,
v.max_mag_g_fov,v.mad_mag_g_fov,v.skewness_mag_g_fov,g.blended,g.ipd_frac_multi_peak
FROM gaiadr4.vari_summary AS v JOIN gaiadr4.gaia_source AS g ON g.source_id=v.source_id
WHERE v.source_id>{cursor} AND v.num_selected_g_fov>=40 AND v.median_mag_g_fov<15.5
AND v.max_mag_g_fov-v.median_mag_g_fov>0.6 AND v.mad_mag_g_fov<0.10 ORDER BY v.source_id"""


def fetch(refs, url, ttl=None, *, validate=None, timeout=120):
    def checked(path):
        data = path.read_bytes()
        head = data[:256].removeprefix(b"\xef\xbb\xbf").lstrip().lower()
        if not head or head.startswith(
            (b"<!doctype", b"<html", b"<?xml", b"<votable", b"content-type:")
        ):
            raise ValueError("Archive returned a document or error page")
        if "/asu-tsv?" in url and re.search(
            rb"(?im)^#INFO\s+(?:error|overflow|query_status\s*=\s*(?:error|overflow))\b",
            data,
        ):
            raise ValueError("VizieR reported an error or truncated result")
        if validate:
            validate(data)
        return data

    cached = pointer(url)
    if cached.is_file() and (ttl is None or time.time() - cached.stat().st_mtime < ttl):
        try:
            record = get(url, "text")
            data = checked(RAW / record["sha256"])
        except (ValueError, FileNotFoundError):
            # Preserve the previous blob. Only a validated replacement moves the pointer.
            pass
        else:
            refs.append(record)
            return data
    if not RAW.exists():
        RAW.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=RAW) as staging:
        # The queue owns retry timing. Never hammer a failing data server.
        path = Path(staging) / "response"
        with (
            archive_budget(url, lab=True),
            urlopen(
                Request(url, headers={"User-Agent": "fOrbit/0.2 astronomy research"}),
                timeout=timeout,
            ) as reply,
            path.open("wb") as f,
        ):
            while chunk := reply.read(262144):
                if f.tell() + len(chunk) > 48 * 1024**2:
                    raise ValueError("Oversize archive response")
                f.write(chunk)
            if (
                f.tell() == 0
                or int(reply.headers.get("Content-Length", f.tell())) != f.tell()
            ):
                raise ValueError("Incomplete download")
        data = checked(path)
        record = ingest(path, url, "text")
    refs.append(record)
    return data


def tap(refs, base, query, fields, ttl=None):
    url = base + urlencode(
        dict(
            REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=" ".join(query.split())
        )
    )
    return science.table(
        fetch(refs, url, ttl, validate=lambda data: science.table(data, fields)), fields
    )


def cone(r, radius):
    return (
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(r['ra']):.8f},"
        f"{float(r['dec']):.8f},{radius:.8f}))"
    )


# The CDS service notice lists both mirrors. A successful HTTP request
# dates our copy, not the mirror's last ingest or completeness.
MIRRORS = (SIMBAD, "https://simbad.idia.ac.za/simbad/sim-tap/sync?")
_mirror_lock = threading.Lock()
_retry_after = {}


def simbad(refs, query):
    params = urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
    ttl = 7 * 86400
    def parse(raw):
        rows = science.table(raw, "main_id otype nbref ra dec")
        if len(rows) > 25 or any(not row["main_id"].strip() for row in rows):
            raise ValueError("Unverified SIMBAD response")
        return rows

    # Share outages across the lab threads. Prefer valid cached evidence
    # even while the service is offline. Don't queue hundreds of timeouts.
    with _mirror_lock:
        def cached(base):
            p = pointer(base + params)
            return p.is_file() and 0 <= time.time() - p.stat().st_mtime < ttl

        for base in sorted(MIRRORS, key=lambda site: not cached(site)):
            if _retry_after.get(base, 0) > time.monotonic() and not cached(base):
                continue
            try:
                raw = fetch(refs, base + params, ttl, validate=parse, timeout=18)
                return parse(raw)
            except (OSError, ValueError) as exc:
                if isinstance(exc, HTTPError) and exc.code == 429:
                    _retry_after[base] = time.monotonic() + 1800
                    raise
                _retry_after[base] = time.monotonic() + 600
        raise ValueError("SIMBAD mirrors unavailable. No negative inference.")


def prior(refs, r, radius=7):
    rows = simbad(
        refs, "SELECT TOP 25 main_id,otype,nbref,ra,dec FROM basic WHERE "
        + cone(r, radius / 3600)
    )
    return dict(
        elg=PRIOR.get(r.get("source_id")),
        simbad=rows,
        radius_arcsec=radius,
        limit_reached=len(rows) >= 25,
        novelty="unresolved",
    )


def enqueue(c, lane, target, rank, payload):
    return c.execute(
        """insert or ignore into lab_queue(lane,target,rank,payload)
        select ?,?,?,? where not exists (select 1 from lab_result where lane=? and target=?)""",
        (lane, target, rank, json.dumps(payload, allow_nan=False), lane, target),
    ).rowcount


def page(c, lane, cursor):
    refs = []
    picks = []
    if lane == "Forensics":
        count = companion_review.schedule(c, enqueue)
        return cursor + count, count, 60
    if lane == "FieldChecks":
        count = companion_field.schedule(c, enqueue)
        return cursor + count, count, 180
    if lane == "Controls":
        for k, r in ELG.items():
            if "url" in r:
                enqueue(c, lane, k, 100 - int(k[4:]), r)
        return len(ELG), len(ELG) - cursor, 86400
    if lane == "TESS":
        return tess_page(c, lane, cursor)
    if lane == "Infrared":
        # Equal-area spiral. The first field is deliberately a known control.
        k = cursor % 50000
        ra, dec = (
            (238.40762, 40.47922)
            if not k
            else (
                (k * 137.507764) % 360,
                math.degrees(math.asin(1 - 2 * (k - 0.5) / 50000)),
            )
        )
        sql = (
            """SELECT TOP 1500 designation,ra,dec,w1mpro,w2mpro,w2sigmpro,w3mpro,w3sigmpro,
        w3snr,w4snr,w4mpro,cc_flags,ext_flg,nb,w3rchi2 FROM allwise_p3as_psd WHERE """
            + cone(dict(ra=ra, dec=dec), 0.55)
            + " AND w3snr>=5 AND w1mpro<14"
        )
        rows = tap(refs, IRSA, sql, "designation w2sigmpro w3mpro")
        for r in rows:
            try:
                color = science.wise_color(r)
            except (ValueError, TypeError):
                continue
            if color:
                picks.append((float(r["w3snr"]) * min(2, color), r["designation"], r))
        end = cursor + 1
    else:
        query = (
            DIPS.format(cursor=cursor)
            if lane == "Fading"
            else BINARY
            + f"""
            n.source_id>{cursor} AND m.m1>0.1 AND m.m2>0.6 AND m.fluxratio_upper<0.05
            AND n.period BETWEEN 15 AND 5000 AND n.significance>10 AND n.solution_type='Orbital'
            ORDER BY n.source_id"""
        )
        rows = tap(refs, GAIA, query, "source_id ra dec")
        if not rows:
            return cursor, 0, 86400
        ids = [int(r["source_id"]) for r in rows]
        if ids != sorted(ids) or min(ids) <= cursor:
            raise ValueError("Invalid keyset page")
        end = ids[-1]
        for r in rows:
            if not science.clean(r) or r["source_id"] in PRIOR:
                continue
            try:
                if lane == "Companions":
                    a = science.assess(r)
                    if a["flags"] or a["stressed_solar"] < 0.5:
                        continue
                    rank = a["stressed_solar"] * math.log(float(r["significance"]))
                else:
                    rank = science.number(r, "skewness_mag_g_fov")
                    if rank < 2:
                        continue
                picks.append((rank, r["source_id"], r))
            except (TypeError, ValueError):
                continue
    # Retain page provenance so the selection can be reconstructed, including rejects.
    c.execute(
        "insert or ignore into lab_pages values(?,?,?,?,?,?)",
        (lane, cursor, end, len(rows), len(picks), json.dumps(refs)),
    )
    limit = {"Infrared": 6, "Companions": 3, "Fading": 6}[lane]
    for score, key, r in sorted(picks, key=lambda x: -x[0])[:limit]:
        enqueue(c, lane, key, score, dict(row=r, refs=refs))
    return end, len(rows), 300


def control(key, item, refs):
    data = fetch(refs, item["url"])
    if refs[-1]["sha256"] != item["sha256"]:
        raise ValueError("Control checksum changed")
    if key in ("ELG-1", "ELG-5"):
        check = science.split_photometry(data)
        label = "W3 repeated" if check["repeated"] else "W3 below cut"
        return "reference", label, dict(control=item, check=check), None
    ids = ",".join(
        r["source_id"]
        for k, r in ELG.items()
        if r.get("url") and k not in ("ELG-1", "ELG-5")
    )
    rows = tap(
        refs, GAIA, BINARY + "n.source_id in (" + ids + ")", "source_id period m1"
    )
    matching = [r for r in rows if r["source_id"] == item["source_id"] and r["m1"]]
    r = max(matching, key=lambda x: float(x["significance"]))
    if key in ("ELG-23", "ELG-24"):
        return (
            "reference",
            "Coverage uncertain",
            dict(
                control=item,
                row=r,
                assessment=science.assess(r),
                scope="Catalogue only, no epoch refit",
            ),
            None,
        )
    _state, label, evidence, unit = orbital(data, r)
    return "reference", label, dict(evidence, control=item), unit


def orbital(data, r):
    unit = science.work_unit(data, r)
    solution = orbit_worker.solve(unit)
    check = science.orbit_flags(r, solution)
    best = solution["models"][0]["days"]
    label = (
        "Competing orbit"
        if "Competing orbit" in check["flags"]
        else f"{best:,.2f} d orbit"
    )
    return (
        "incomplete" if check["flags"] else "review",
        label,
        dict(row=r, assessment=check, solution=solution),
        unit,
    )


def companion(r, refs):
    source = int(r["source_id"])
    url = "https://gea.esac.esa.int/data-server/data?" + urlencode(
        dict(
            RETRIEVAL_TYPE="EPOCH_ASTROMETRY",
            ID=source,
            RELEASE="Gaia DR4",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            FORMAT="CSV",
        )
    )
    # Only one worker runs this lane. Share an outage cooldown across sources.
    cooldown = DATA / "lab" / "datalink.cooldown"
    problem = "cooldown"
    data = None
    if (
        pointer(url).exists()
        or not cooldown.exists()
        or time.time() - cooldown.stat().st_mtime > 3600
    ):
        try:
            data = fetch(refs, url, validate=lambda raw: science.work_unit(raw, r))
        except (OSError, ValueError) as exc:
            if isinstance(exc, HTTPError) and exc.code == 429:
                raise
            problem = str(exc)
            if not isinstance(exc, HTTPError) or exc.code >= 500:
                cooldown.touch()
    if data is None:
        try:
            data, version = gaia_epochs.golden(source, refs, fetch)
        except HTTPError:
            raise
        except (OSError, ValueError) as exc:
            raise ValueError(f"DR4 Golden Sample {exc} / DataLink {problem}") from exc
        origin = dict(
            provider="ESA DR4 Golden Sample", transits=len(data), pyarrow=version
        )
    else:
        origin = dict(provider="ESA DR4 DataLink")
    state, label, evidence, unit = orbital(data, r)
    evidence["epochs"] = origin
    evidence["prior"] = prior(refs, r)
    return state, label, evidence, unit


def infrared(r, refs):
    rows = tap(
        refs,
        GAIA,
        """SELECT TOP 100 source_id,ra,dec,ref_epoch,pmra,pmdec,parallax,
        parallax_error,tentative_parallax_bias,phot_g_mean_mag,blended,ipd_frac_multi_peak
        FROM gaiadr4.gaia_source WHERE """
        + cone(r, 0.01),
        "source_id ra dec",
    )
    match = science.counterpart(r, rows) if len(rows) < 100 else None
    evidence = dict(row=r, color_mag=science.wise_color(r), counterpart=match)
    if not match:
        return "excluded", "No isolated stellar match", evidence, None
    evidence["prior"] = prior(refs, dict(r, source_id=match["source_id"]))
    visits = tap(
        refs,
        IRSA,
        """SELECT TOP 5000 mjd,ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro,
        qual_frame,qi_fact,cc_flags,ph_qual FROM neowiser_p1bs_psd WHERE """
        + cone(r, 0.001),
        "w2mpro mjd",
    )
    evidence["monitoring"] = science.wise_visits(visits)
    if evidence["prior"]["elg"]:
        return "reference", evidence["prior"]["elg"] + " • known field", evidence, None
    if evidence["monitoring"]["months"] < 3:
        return "incomplete", "Sparse W2 history", evidence, None
    return "review", "Red W2 − W3 color", evidence, None


def fading(r, refs):
    evidence = dict(row=r)
    area = json.loads(
        fetch(refs, PATROL + "cone?" + urlencode(dict(ra=r["ra"], dec=r["dec"], r=10)))
    )
    rows = area["rows"]
    if len(rows) != 1 or area["truncated"] or rows[0]["sep_arcsec"] > 2:
        return "incomplete", "No unique counterpart", evidence, None
    star = PATROL + str(int(rows[0]["star_id"]))
    data = fetch(refs, star + "/gaia/photometry")
    raw = json.loads(data)
    if raw["gaia_release"] != "dr4" or raw["source_id"] != r["source_id"]:
        return "incomplete", "Different Gaia source", evidence, None
    checks = science.gaia_dip(data, r["source_id"])
    evidence["gaia"] = checks
    event = checks["g"]["event"]
    raw = fetch(refs, star + "/lc?format=csv&exclude_quality=1559&rows=all", 86400)
    obs = science.table(
        b"\n".join(line for line in raw.splitlines() if not line.startswith(b"#")),
        "bjd mag mag_err quality detected band limit",
    )
    external, dropout = science.dropout(obs)
    evidence["dropout"] = dropout
    evidence["asas_sn"] = external
    if dropout or event or external.get("event"):
        evidence["prior"] = prior(refs, r)
    if dropout:
        return "review", "Sustained non-detections", evidence, None
    if not event:
        if external.get("event"):
            return "incomplete", "Ground dip only", evidence, None
        return (
            "incomplete"
            if min(checks["g"]["nights"], external["nights"]) < 15
            else "excluded",
            "No sustained dip",
            evidence,
            None,
        )
    evidence["other_gaia_bands"] = [
        b for b in ("bp", "rp") if science.overlap(event, checks[b]["event"])
    ]
    if science.overlap(event, external["event"]):
        return "review", "Two surveys show fading", evidence, None
    return "incomplete", "Needs independent epochs", evidence, None


def tess_page(c, lane, cursor):
    rows = c.execute(
        "select rowid,* from tile_runs where rowid>? order by rowid limit 100",
        (cursor,),
    ).fetchall()
    count = 0
    for row in rows:
        cursor = row["rowid"]
        for lead in json.loads(row["doc"])["leads"]:
            key = f"S{row['sector']} C{row['cam']}.{row['ccd']} #{lead['index']}"
            rank = (
                lead["snr"]
                * min(len(lead["events"]), 5)
                / math.sqrt(max(1000, lead["depth_ppm"]))
            )
            count += enqueue(
                c, lane, key, rank, dict(digest=row["digest"], index=lead["index"])
            )
    return cursor, count, 300


def tess(c, item, refs):
    digest = item["digest"]
    doc = fb.read(tiles.REPORTS / (digest + ".json"))
    t, _, checksum = tiles.inputs(c, [r["digest"] for r in doc["inputs"]])
    if checksum != doc["flux_sha256"]:
        raise ValueError("Changed training data")
    lead = next(
        lead for lead in doc["result"]["leads"] if lead["index"] == item["index"]
    )
    field = field_catalogue.check(c, lead)
    url = (
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?"
        f"ra={lead['ra']:.7f}&dec={lead['dec']:.7f}&x=9&y=9&units=px&sector={doc['sector']}"
    )
    detector = (doc["cam"], doc["ccd"])
    check = compare(fetch(refs, url, 86400), lead, doc["sector"], t, detector=detector)
    check["training_detector"] = list(detector)
    evidence = dict(cutout=check, original=digest, lead=lead, training_sha256=checksum, local_catalogue=field)
    state = "incomplete"
    if check["status"] == "Depth repeated":
        return "incomplete", "Checking historical coverage", evidence, None
    elif check["status"] == "Depth not recovered":
        state = "excluded"
    return state, check["status"], evidence, None


def earlier_sectors(c, refs, evidence):
    lead = evidence["lead"]
    evidence["local_catalogue"] = field_catalogue.check(c, lead)
    if not evidence["local_catalogue"]["complete"]:
        # Keep the queued follow-up for retry when the release refreshes.
        raise ValueError("Waiting on local catalogue: " + evidence["local_catalogue"]["error"])
    sector = fb.read(tiles.REPORTS / (evidence["original"] + ".json"))["sector"]
    # A TICA peak is not a sub-arcsecond stellar coordinate. Cover the wide aperture and margin.
    evidence["prior"] = prior(refs, lead, 90)
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode(
        {
            "-source": "B/vsx/vsx",
            "-c": f"{lead['ra']:.8f}{lead['dec']:+.8f}",
            "-c.rs": 90,
            "-out.max": 50,
            "-out": "Name,Type,Period,Epoch,RAJ2000,DEJ2000",
        }
    )
    variables = vsx(
        fetch(refs, url, 86400 * 7, validate=lambda data: vsx(data, lead)), lead
    )
    evidence["prior"]["vsx"] = variables
    endpoint = "https://mast.stsci.edu/tesscut/api/v0.1/"
    coords = f"ra={lead['ra']:.8f}&dec={lead['dec']:.8f}"
    fields = json.loads(fetch(refs, endpoint + "sector?" + coords, 86400 * 7))[
        "results"
    ]
    old = sorted({int(x["sector"]) for x in fields if 0 < int(x["sector"]) < sector})
    # Sample two independent observing seasons when available.
    separated = [x for x in old if x < sector - 12]
    chosen = sorted(set(old[:1] + (separated or old)[-1:]))
    history = {}
    for sec in chosen:
        url = (
            endpoint + f"astrocut?ra={lead['ra']:.7f}&dec={lead['dec']:.7f}"
            f"&x=9&y=9&units=px&sector={sec}"
        )
        history[str(sec)] = compare(fetch(refs, url), lead, sec)
    evidence.update(available_sectors=old, history=history)
    variable_types = {
        "EB",
        "EB*",
        "EB?",
        "V*",
        "V*?",
        "BY*",
        "BY?",
        "RotV*",
        "Ro*",
        "RS*",
        "RS?",
    }
    flagged = [r for r in evidence["prior"]["simbad"] if r["otype"] in variable_types]
    evidence["prior"]["variable_types"] = flagged
    if variables or flagged:
        return "incomplete", "Variable in field", evidence, None
    if evidence["prior"]["limit_reached"]:
        return "incomplete", "Crowded field", evidence, None
    if not any(v.get("fits") for v in history.values()):
        return "incomplete", "No usable earlier sector", evidence, None
    if reason := field_catalogue.hold(evidence["local_catalogue"]):
        return "incomplete", reason, evidence, None
    return "review", "Historical refit available", evidence, None


def station_review(c):
    # Generate drafts for existing review lanes, preserving their original run IDs.
    for r in c.execute("""select r.*,s.kic,s.doc as stats,a.links from records r
            join statistics s using(id) left join coverage a on a.kic=s.kic
            where r.review=1 and r.source='kepler'""").fetchall():
        d = fb.read(fb.resolve(r["id"]))
        outcomes = [
            dict(plan=o[0], visit=o[1], result=json.loads(o[2]))
            for o in c.execute(
                """select p.id,o.visit,o.doc from predictions p join outcomes o using(id)
               where p.kic=? order by p.id,o.visit""",
                (r["kic"],),
            )
        ]
        detail = metrics.info(c, {"kic": r["kic"]}) or {}
        gates = detail.get("review", {}).get("blockers", ["Review data missing"])
        if detail.get("evidence", {}).get("run") != r["id"]:
            gates = ["Evidence belongs to a different run"]
        evidence = dict(
            blockers=gates,
            vetting=detail.get("vetting")
            if detail.get("evidence", {}).get("run") == r["id"]
            else None,
            adjustment=detail.get("adjustment"),
            models=detail.get("models"),
            replication=detail.get("replication"),
            centroids=detail.get("centroids"),
            run=r["id"],
            ra=r["ra"],
            dec=r["dec"],
            statistics=json.loads(r["stats"]),
            catalogues=detail.get("links"),
            survey=detail.get("version"),
            survey_stamp=detail.get("stamp"),
            prefilter=detail.get("prefilter")
            if detail.get("evidence", {}).get("run") == r["id"]
            else None,
            prediction=(detail.get("plan") or {}).get("id"),
            outcomes=outcomes,
        )
        if not evidence["prefilter"]:
            gates.append("Kepler prefilter unavailable")
        with c:
            save(
                c,
                "Kepler",
                r["name"],
                "incomplete" if gates else "review",
                f"{r['period']:.5f} d • transit screen",
                evidence,
                list(d["inputs"].values()),
            )
    for key, raw in c.execute(
        "select id,doc from stacks where json_array_length(doc,'$.tracks')>0"
    ).fetchall():
        d = json.loads(raw)
        digest = d.pop("digest")
        if fb.identity(d) != digest:
            raise ValueError("Changed stack")
        for i, tr in enumerate(d["tracks"]):
            if (
                tr["matches"]
                or d["skybot"].get("matches")
                and d["skybot"]["matches"][i]
            ):
                continue
            links = [k for k in d["links"] if k["track"] == i]
            evidence = dict(
                run=key, stack=digest, track=tr, skybot=d["skybot"], links=links
            )
            with c:
                save(
                    c,
                    "Motion",
                    d["date"] + " " + key[:8] + " #" + str(i + 1),
                    "review" if links else "incomplete",
                    "Link to inspect" if links else "One night only",
                    evidence,
                    list(fb.read(fb.resolve(key))["inputs"].values()),
                )


def check_reference(key, evidence):
    if key in ("ELG-1", "ELG-5"):
        return evidence["check"]["repeated"] == (key == "ELG-1")
    a = evidence["assessment"]
    if key in ("ELG-23", "ELG-24"):
        return "Periastron coverage needs review" in a["flags"]
    result = evidence["solution"]
    if key in ("ELG-6", "ELG-27", "ELG-29"):
        # Retain both modes. A flag alone cannot establish an alias recovery.
        periods = {"ELG-6": (67, 227), "ELG-27": (90, 1363), "ELG-29": (80, 475)}[key]
        return "Competing orbit" in a["flags"] and all(
            any(abs(m["days"] / p - 1) < 0.03 for m in result["models"][:2])
            for p in periods
        )
    return (
        not a["flags"]
        and result["catalog_offset_cycles"] < 0.15
        and (key != "ELG-21" or 0.4 < a["fit_mass_solar"] < 0.6)
    )


def process(c, lane, record):
    key = record["target"]
    item = json.loads(record["payload"])
    if lane == "Forensics":
        return companion_review.process(c, sys.modules[__name__], key, item["parent"])
    if lane == "FieldChecks":
        return companion_field.process(c, sys.modules[__name__], key, item["parent"])
    refs = item.get("refs", [])
    if lane == "TESS" and "follow" in item:
        old = fb.read(DATA / "lab" / (item["follow"] + ".json"))
        if old["program"] != lane or old["target"] != key:
            raise ValueError("Follow-up mismatch")
        refs = [ref for ref in old["inputs"] if "/astrocut?" in ref["url"]][:1]
        result = earlier_sectors(c, refs, old["evidence"])
    elif lane == "TESS":
        result = tess(c, item, refs)
    elif lane == "Controls":
        result = control(key, item, refs)
    elif lane == "Companions":
        result = companion(item["row"], refs)
    else:
        result = {"Infrared": infrared, "Fading": fading}[lane](item["row"], refs)
    state, label, evidence, unit = result
    if lane == "Companions" and state == "review":
        state = "queued"
    if lane == "Controls":
        evidence["expectation_met"] = check_reference(key, evidence)
        if not evidence["expectation_met"]:
            label = "Regression • " + label
    with c:
        save(c, lane, key, state, label, evidence, refs, unit)
        c.execute("delete from lab_queue where lane=? and target=?", (lane, key))
        if lane == "TESS" and label == "Checking historical coverage":
            queue_history(c)
    print(lane, key, state, label, flush=True)


def cycle(c, lane):
    from archive_space import archive_has_room
    if not archive_has_room(ROOT):
        return 30
    if lane == "Calibration":
        return calibration_review.refresh()
    if lane == "Catalogues":
        try:
            field_catalogue.prepare(fetch)
        except (ValueError, OSError) as exc:
            print("Field catalogue unavailable", str(exc)[:120], flush=True)
        return shortlist.refresh(c, sys.modules[__name__])
    if lane == "Station":
        station_review(c)
        (DATA / "lab" / "heartbeat").touch()
        missing = c.execute("""select 1 from statistics s join records r using(id)
          left join lab_crosscheck x using(kic) where r.review=1 and (x.kic is null or json_extract(x.doc,'$.Gaia.value.target_epoch') is null) limit 1""").fetchone()
        return 30 if missing else 300
    now = time.time()
    row = c.execute("select * from lab_feed where lane=?", (lane,)).fetchone()
    n = c.execute("select count(*) from lab_queue where lane=?", (lane,)).fetchone()[0]
    if now >= row["next"] and (n < 12 or lane == "TESS"):
        try:
            with c:
                cursor, count, delay = page(c, lane, row["cursor"])
                c.execute(
                    """update lab_feed set stamp=?,cursor=?,examined=examined+?,next=?,
                          failures=0,failure=null where lane=?""",
                    (utc(), cursor, count, time.time() + delay, lane),
                )
        except Exception as exc:
            traceback.print_exc()
            with c:
                c.execute(
                    "update lab_feed set failure=?,failures=failures+1,next=? where lane=?",
                    (
                        str(exc)[:150],
                        time.time() + min(7200, 120 * 2 ** min(6, row["failures"])),
                        lane,
                    ),
                )
    job = c.execute(
        """select * from lab_queue where lane=? and due<=?
        order by rank desc,target limit 1""",
        (lane, time.time()),
    ).fetchone()
    if not job:
        return 30
    try:
        process(c, lane, job)
    except Exception as exc:
        delay = min(86400, 300 * 2 ** min(9, job["attempts"]))
        if isinstance(exc, HTTPError) and exc.code == 429:
            retry = exc.headers.get("Retry-After", "")
            delay = max(delay, int(retry) if retry.isdecimal() else 900)
        print(lane, job["target"], "deferred", str(exc)[:160], flush=True)
        with c:
            c.execute(
                """update lab_queue set attempts=attempts+1,due=?,failure=?
                where lane=? and target=?""",
                (time.time() + delay, str(exc)[:150], lane, job["target"]),
            )
        if isinstance(exc, HTTPError) and exc.code == 429:
            return delay
        return min(delay, 120) if lane == "Companions" else 20
    # Network pacing happens on a cache miss. A local replay costs no requests.
    return 0


def worker(lane):
    with closing(connect()) as c:
        while True:
            try:
                delay = cycle(c, lane)
            except Exception:
                traceback.print_exc()
                delay = 180
            time.sleep(delay)


def queue_history(c):
    c.execute("""insert or ignore into lab_queue(lane,target,rank,payload)
        select lane,target,1000,json_object('follow',digest) from lab_result
        where lane='TESS' and summary in ('Depth repeated','Checking historical coverage')""")


def main():
    lock = (DATA / "lab.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    lanes = [
        "Controls",
        "Station",
        "Catalogues",
        "Calibration",
        "Companions",
        "Forensics",
        "FieldChecks",
        "Fading",
        "Infrared",
        "TESS",
    ]
    with closing(connect()) as c, c:
        init(c)
        source_hashes()
        queue_history(c)
        c.execute("""create table if not exists lab_pages(lane text,start integer,end integer,
                     examined integer,eligible integer,refs text,primary key(lane,start))""")
        c.executemany(
            "insert or ignore into lab_feed(lane) values(?)",
            [(k,) for k in lanes if k not in ("Station", "Catalogues", "Calibration")],
        )
    with ThreadPoolExecutor(max_workers=len(lanes)) as pool:
        list(pool.map(worker, lanes))


if __name__ == "__main__":
    main()
