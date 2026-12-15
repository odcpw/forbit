"""Coverage of catalogue evidence on the already examined round-three controls.

Public replay uses anonymous cells. Re-extraction is optional and needs the
original station. No roster is sent to the catalogue or written to disk.
"""

import argparse
import hashlib
import json
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = (
    "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
    "-source=J/A%2bA/696/A243/tablea1&-out=KIC,GaiaDR3,RUWE,FlRVvar,FlNSS,FlagCMD,BP-RP0,G0MAG"
    "&-out.max=unlimited"
)
KBONUS = "2e6d5a87cb90f941bdc207aef93d61847df228ae7d56ffd38d3ab9255dd30fcf"
DIGEST = "3ae76e96ae953c5ce1f1461faaec00f28ac37ec90ffc2735aa6a695b751110fa"
UNTIL = "2026-12-15T16:03:24+00:00"
VERSION = "a0b46f4837adf3c338f74a5b993016e4001264ab665e7ecb86437d53b30ab84f"
VETTING = "7ca44a5a09a11af231b6b87e2381be13cf723aa31a67480135242e32f9166be8"
EXPECTED = {"planet": 6862, "binary": 203, "blend": 11, "inverse": 6}

# Query only the spent controls of the fixed run. Send back the two keys,
# coverage stratum and measured diagnostic, never the complete instrument rows.
QUERY = """
import json, sqlite3, sys, hashlib, math
from astropy.io import fits
import numpy as np
until,version,vetting,expected = sys.argv[1:]
with open('../selection/source.fits','rb') as src:
    if hashlib.file_digest(src,'sha256').hexdigest()!=expected:
        raise ValueError('source catalogue changed')
db=sqlite3.connect('file:index.db?mode=ro',uri=True,timeout=5)
db.execute('pragma query_only=on')
db.execute('begin')
sql = '''select t.kic,t.kind,t.doc,v.gaia,v.dr from trials t
         left join coverage v on t.kic=v.kic
         where t.passed=1 and t.stamp<=? and json_extract(t.doc,'$.version')=?'''
spent={}
for k,kind,doc,gaia,dr in db.execute(sql,(until,version)):
    x=json.loads(doc)
    if not x["trials"] or x["params"].get("skipped") is not None: continue
    if (x.get("cpu") or {}).get("status")!="Needs review": continue
    v=x["vetting"]
    if v["state"]!="clear": continue
    p=x["params"].get("period")
    if kind!="inverse" and (not p or abs(x["cpu"]["period"]/p-1)>=0.0002): continue
    if str(x["star"]["kic"])!=str(k) or x["kind"]!=kind or v["source"]!=vetting:
        raise ValueError("cohort mismatch")
    aperture=[v["apertures"][w]["excess_snr"] for w in ("early","late")]
    depth=min(v["apertures"][w]["sap_ppm"] for w in ("early","late")) * 1e-6
    key=(int(k),gaia)
    if key in spent: raise ValueError("repeated host")
    spent[key]=(kind,dr,aperture,depth)
db.close()
with fits.open("../selection/source.fits") as h:
    d=h[1].data
    lookup={}
    allowed=np.isin(d["kic"],[k for k,g in spent])
    for k,gaia,b,r,c in zip(*(d[f][allowed] for f in
        ("kic","gaia_designation","phot_bp_mean_mag","phot_rp_mean_mag","crowdsap"))):
        key=int(k),str(gaia)
        if key in spent:
            if key in lookup: raise ValueError("ambiguous KBONUS match")
            lookup[key]=(float(b),float(r),float(c))
for key,(kind,dr,aperture,depth) in spent.items():
    b,r,c=lookup[key]
    if not math.isfinite(depth): raise ValueError("invalid depth")
    colour=0<b<30 and 0<r<30
    # Nominal all-contaminants-vanish scenario. No uncertainty model is assumed.
    budget="unknown" if not 0<=c<=1 else "over" if depth>1-c else "within"
    print(json.dumps((*key,kind,dr,aperture,colour,budget),allow_nan=False))
"""


def catalog(path):
    lines = [
        r for r in path.read_text().splitlines() if r.strip() and not r.startswith("#")
    ]
    if lines[0].split() != [
        "KIC",
        "GaiaDR3",
        "RUWE",
        "FlRVvar",
        "FlNSS",
        "FlagCMD",
        "BP-RP0",
        "G0MAG",
    ]:
        raise ValueError("different catalogue columns")
    data = sorted(lines[3:])
    if (
        len(data) != 196762
        or hashlib.sha256(("\n".join(data) + "\n").encode()).hexdigest() != DIGEST
    ):
        raise ValueError("catalogue incomplete or different version")
    records, count = {}, Counter()
    for row in data:
        k, sid, ruwe, rv, nss, cmd, colour, mag = [v.strip() for v in row.split("\t")]
        if int(k) in records:
            raise ValueError("repeated KIC")
        flags = (
            ("r" if float(ruwe) >= 1.4 else "-") if ruwe else "?",
            "v" if int(rv) else "-",
            "n" if int(nss) else "-",
            ("c" if cmd == "Photometric_Binary" else "-") if colour and mag else "?",
        )
        records[int(k)] = (sid, "".join(flags))
        count[sid] += 1
    return records, count


def extract(path, host):
    records, count = catalog(path)
    data = subprocess.check_output(
        [
            "ssh",
            "-o",
            "BatchMode=yes",
            "-o",
            "StrictHostKeyChecking=yes",
            "--",
            host,
            f"cd ~/.local/share/forbit/station && ~/.local/opt/forbit/.venv/bin/python -B - {UNTIL} {VERSION} {VETTING} {KBONUS}",
        ],
        input=QUERY.encode(),
    )
    cells, seen, ids = Counter(), set(), Counter()
    rows = [json.loads(row) for row in data.splitlines()]
    ids.update(x[1] for x in rows if x[1])
    for k, gaia, kind, dr, scores, colour, budget in rows:
        if k in seen or dr not in ("complete", "partial", "outside"):
            raise ValueError("repeated or unexpected host")
        seen.add(k)
        # Round-three excess-aperture advisory. Never use the injected class
        # or orbital parameters to construct an advisory or a match.
        aperture = min(scores) >= 3 and sum(scores) >= 8
        if k not in records:
            match = "absent"
        else:
            sid, flags = records[k]
            if count[sid] != 1 or ids[gaia] != 1:
                match = "ambiguous"
            elif gaia != "Gaia DR3 " + sid:
                match = "disagree"
            else:
                match = flags
        cells[kind, dr, aperture, match, colour, budget] += 1
    return {
        "through": UNTIL,
        "version": VERSION,
        "catalogue_sha256": DIGEST,
        "kbonus_sha256": KBONUS,
        "columns": [
            "n",
            "control",
            "DR25",
            "aperture_advisory",
            "catalogue",
            "raw_colour",
            "sap_budget",
        ],
        "rows": [[v, *k] for k, v in sorted(cells.items())],
    }


def summarize(doc):
    if (
        doc["through"],
        doc["version"],
        doc["catalogue_sha256"],
        doc["kbonus_sha256"],
    ) != (UNTIL, VERSION, DIGEST, KBONUS):
        raise ValueError("unexpected source")
    total, by_kind, by_coverage = Counter(), defaultdict(Counter), defaultdict(Counter)
    for n, kind, dr, aperture, match, colour, budget in doc["rows"]:
        if type(colour) is not bool or budget not in ("within", "over", "unknown"):
            raise ValueError("invalid photometric data")
        if (
            type(n) is not int
            or n < 1
            or type(aperture) is not bool
            or dr not in ("complete", "partial", "outside")
        ):
            raise ValueError("invalid cell")
        for c in (total, by_kind[kind], by_coverage[dr]):
            c["hosts"] += n
            c["aperture"] += n * aperture
            c["raw_colour"] += n * colour
            c["sap_budget_" + budget] += n
            if match in ("absent", "ambiguous", "disagree"):
                c[match] += n
                continue
            if len(match) != 4 or any(
                v not in opts
                for v, opts in zip(match, ("r-?", "v-", "n-", "c-?"), strict=True)
            ):
                raise ValueError("invalid evidence")
            c["linked"] += n
            c["ruwe_available"] += n * (match[0] != "?")
            c["cmd_available"] += n * (match[3] != "?")
            for f, field in zip(
                "rvnc",
                ("ruwe_high", "rv_variable_flag", "non_single_star", "cmd_binary"),
                strict=True,
            ):
                c[field] += n * (f in match)
            sources = sum(f in match for f in "rvnc")
            c["any_context"] += n * (sources > 0)
            c["multiple_context"] += n * (sources >= 2)
            c["aperture_and_context"] += n * (aperture and sources > 0)
    if {k: v["hosts"] for k, v in by_kind.items()} != EXPECTED:
        raise ValueError("control count changed")
    return {"all": total, "by_control": by_kind, "by_dr25": by_coverage}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract", nargs=2, metavar=("CATALOGUE_TSV", "HOST"))
    parser.add_argument("--url", action="store_true")
    args = parser.parse_args()
    if args.url:
        print(SOURCE)
    elif args.extract:
        doc = extract(Path(args.extract[0]), args.extract[1])
        summarize(doc)
        print(json.dumps(doc, sort_keys=True, allow_nan=False))
    else:
        print(
            json.dumps(
                summarize(json.loads((HERE / "cells.json").read_bytes())),
                sort_keys=True,
                indent=2,
            )
        )
