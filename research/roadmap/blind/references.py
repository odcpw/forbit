"""05/17 | Make a private position roster and a separate RV key before TESS selection."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import secrets
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

NSS = "NssTwoBodyOrbit_1.csv.gz"
SB9 = "heasarc_sborbitcat.tdat.gz"
FILTER = (
    " WHERE n.nss_solution_type IN ('SB1','SB1C','SB2','SB2C')"
    " AND n.period BETWEEN 0.4 AND 10"
)
TAP = "https://gea.esac.esa.int/tap-server/tap/sync?"


def tap(query):
    return TAP + urlencode(
        {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": query + FILTER,
            "MAXREC": 100000,
        }
    )


SOURCES = {
    NSS: (
        "https://cdn.gea.esac.esa.int/Gaia/gdr3/Non-single_stars/nss_two_body_orbit/"
        + NSS,
        "df1b93069a88b36ae45d299f351eaf7b30edc00b9f959a7023e29214144b36ce",
    ),
    SB9: (
        "https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/" + SB9,
        "8c6ab664da36ad27b226e8006f3aa92e69a5b39370b54befc2113085b75952a4",
    ),
    "coords.csv": (
        tap(
            "SELECT g.source_id,g.ra,g.dec,g.pmra,g.pmdec,g.phot_g_mean_mag,"
            "g.duplicated_source,g.ipd_frac_multi_peak,g.ipd_frac_odd_win,g.ruwe,"
            "g.phot_variable_flag FROM gaiadr3.gaia_source AS g JOIN "
            "gaiadr3.nss_two_body_orbit AS n ON n.source_id=g.source_id"
        ),
        "57d1fa9f179d5415f0e80aee5be8de5c13595d41ebde124baee07f4f4f5c88ae",
    ),
    "cu7.csv": (
        tap(
            "SELECT v.source_id FROM gaiadr3.vari_eclipsing_binary AS v JOIN "
            "gaiadr3.nss_two_body_orbit AS n ON n.source_id=v.source_id"
        ),
        "410999a2a2fae4a5cc00755b593dc92d8d1a1e35ef705ebb4fec67ebc9aba873",
    ),
}


def digest(path):
    if path.suffix == ".csv":  # Ignore TAP result ordering.
        return hashlib.sha256(
            "\n".join(sorted(path.read_text().splitlines())).encode()
        ).hexdigest()
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(path, fetch):
    for name, (url, sha) in SOURCES.items():
        target = path / name
        if not target.exists() and fetch:
            req = Request(url, headers={"User-Agent": "fOrbit/1.0 RV benchmark"})
            with urlopen(req, timeout=240) as response:
                data = response.read(180_000_000)
            if len(data) == 180_000_000:
                raise ValueError("Too much data")
            target.write_bytes(data)
        if digest(target) != sha:
            raise ValueError(f"Snapshot changed for {name}")


def historical(path):
    index = defaultdict(list)
    with gzip.open(path / SB9, "rt") as f:
        for line in f:
            if line.startswith("line[1]"):
                cols = line.split()[2:]
            if line.strip() == "<DATA>":
                break
        for line in f:
            if not line.strip() or line.startswith("<"):
                continue
            r = dict(
                zip(cols, line.rstrip("\n").removesuffix("|").split("|"), strict=True)
            )
            ids = re.findall(r"GAIADR3 (\d+)", r["alt_names"])
            for source in ids:
                index[source].append(r if len(ids) == 1 else None)
    return index


def corroborate(rows, period):
    """Return None for conflicting or ambiguous links. Never use SB9 as the label."""
    if not rows:
        return False
    if None in rows or len({r["system_number"] for r in rows}) != 1:
        return None
    if any(abs(float(r["period"]) / period - 1) > 0.001 for r in rows):
        return None
    return any(
        r["ref_orbit"][:4].isdigit()
        and int(r["ref_orbit"][:4]) < 2014
        and not r["period_type"]
        and not r["reference_time_type"]
        and r["reference_time_flag"] == "0"
        and 0 < float(r["period_error"] or 0) <= 0.001 * period
        and int(r["radial_velocity_1_obs"] or 0) >= 10
        and not re.search(
            "photom|eclips|fixed|adopt|assum|light curve",
            r["orbit_note"],
            re.IGNORECASE,
        )
        for r in rows
    )


def precise(r):
    expected = {"SB1": ("127", "0"), "SB2": ("255", str(1 << 23))}
    return (
        (r["bit_index"], r["flags"]) == expected.get(r["nss_solution_type"])
        and r["phot_g_n_obs"] == r["phot_g_n_good_obs"] == "null"
        and int(r["rv_n_good_obs_primary"]) >= 20
        and (r["nss_solution_type"] != "SB2" or int(r["rv_n_good_obs_secondary"]) >= 20)
        and float(r["significance"]) >= 40
        and float(r["efficiency"]) >= 0.2
        and float(r["conf_spectro_period"]) >= 0.999
        and abs(float(r["goodness_of_fit"])) <= 3
        and 0 < float(r["period_error"]) <= 0.0001 * float(r["period"])
    )


def positions(path):
    with (path / "coords.csv").open() as f:
        for g in csv.DictReader(f):
            if (
                g["duplicated_source"] == "false"
                and float(g["ruwe"] or "inf") < 1.4
                and g["ipd_frac_multi_peak"] == g["ipd_frac_odd_win"] == "0"
                and g["pmra"]
                and g["pmdec"]
            ):
                yield (
                    g["source_id"],
                    {k: float(g[k]) for k in ("ra", "dec", "pmra", "pmdec")}
                    | {"gmag": float(g["phot_g_mean_mag"])},
                )


def build(path, salt):
    matched = historical(path)
    pos = dict(positions(path))
    cu7 = set((path / "cu7.csv").read_text().splitlines()[1:])
    count = Counter()
    candidates = {}
    with gzip.open(path / NSS, "rt") as f:
        for r in csv.DictReader(x for x in f if not x.startswith("#")):
            source = r["source_id"]
            count[source] += 1
            if (
                r["nss_solution_type"] in {"SB1", "SB2"}
                and 0.4 <= float(r["period"]) <= 10
            ):
                candidates[source] = r

    roster, labels, flow = [], [], Counter()
    for source, r in candidates.items():
        period = float(r["period"])
        if count[source] != 1:
            flow["multiple_nss"] += 1
        elif not precise(r):
            flow["quality"] += 1
        elif source not in pos:
            flow["astrometry"] += 1
        elif (external := corroborate(matched[source], period)) is None:
            flow["conflict"] += 1
        else:
            key = hashlib.blake2b(source.encode(), key=salt, digest_size=16).hexdigest()
            roster.append({"key": key, **pos[source]})
            labels.append(
                {
                    "key": key,
                    "period": period,
                    "kind": r["nss_solution_type"],
                    "short": period < 2,
                    "cu7": source in cu7,
                    "corroborated": external,
                    "source_id": source,
                    "error": float(r["period_error"]),
                    "sb9": [row["ref_orbit"] for row in matched[source]],
                }
            )
            flow["retained"] += 1
    if len({r["key"] for r in roster}) != len(roster) or not roster:
        raise ValueError("Empty or duplicated references")
    return roster, labels, flow


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    os.umask(0o077)
    path = args.cache
    path.mkdir(parents=True, exist_ok=True)
    verify(path, args.fetch)
    seed = path / "private-salt.bin"
    if not seed.exists():
        with seed.open("xb") as f:
            f.write(secrets.token_bytes(32))
    salt = seed.read_bytes()
    if len(salt) != 32:
        raise ValueError("Bad salt")
    roster, labels, flow = build(path, salt)
    receipt = {"flow": flow}
    for name, rows in (("labels.json", labels), ("roster.json", roster)):
        target = path / name
        blob = json.dumps(
            sorted(rows, key=lambda r: r["key"]), sort_keys=True, allow_nan=False
        ).encode()
        if not target.exists():
            with target.open("xb") as f:
                f.write(blob)
        if target.read_bytes() != blob:
            raise ValueError(f"Refusing to change {name}")
        receipt[name] = digest(target)
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
