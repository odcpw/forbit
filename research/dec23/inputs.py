"""Freeze field IDs and public Gaia DR3 cone results without using signal scores."""

import sys, json, sqlite3, hashlib, time, csv, io
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
import numpy as np
from astropy.coordinates import SkyCoord
from contextlib import closing

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "joint22"), str(HERE.parents[1] / "station")]
import fields
from fields import require

ROOT = Path.home() / ".local/share/forbit"
S = ROOT / "station"
OUT = S / "dec23"
KICS = "12417854 6386787 8459354 9228729 8719931 5989574 8395818".split()


def db():
    return closing(
        sqlite3.connect((S / "index.db").as_uri() + "?mode=ro", uri=True, timeout=10)
    )


def digest(b):
    return hashlib.sha256(b).hexdigest()


def read(p):
    d = json.loads(p.read_bytes())
    require(
        digest(json.dumps(d, sort_keys=True, allow_nan=False).encode()) == p.stem,
        "changed report",
    )
    return d


def run(c, k):
    (h,) = c.execute(
        "select id from records where name=? and source='kepler' and review and stamp<'2026-12-23T10:00:16' order by stamp desc limit 1",
        ("KIC " + k,),
    ).fetchone()
    return h, read(ROOT / "runs" / (h + ".json"))


def save(p, d):
    blob = (json.dumps(d, sort_keys=True, allow_nan=False) + "\n").encode()
    if p.exists():
        require(blob == p.read_bytes(), "changed commitment")
    else:
        with p.open("xb") as f:
            f.write(blob)
    print(p.name, len(d), digest(blob), flush=True)


def cone(name, ra, dec, rad):
    p = OUT / (name + ".csv")
    if not p.exists():
        clause = f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{rad:.7f}))"
        query = (
            "SELECT TOP 3000 source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE phot_g_mean_mag<20.5 AND "
            + clause
        )
        url = "https://gea.esac.esa.int/tap-server/tap/sync?" + urlencode(
            dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)
        )
        time.sleep(2)
        with urlopen(url, timeout=35) as reply:
            b = reply.read(500001)
        require(
            len(b) < 500000
            and b.startswith(b"source_id,ra,dec,pmra,pmdec,phot_g_mean_mag"),
            "bad Gaia table",
        )
        with p.open("xb") as f:
            f.write(b)
    b = p.read_bytes()
    return digest(b), list(csv.DictReader(io.StringIO(b.decode())))


def sky():
    with db() as c:
        for k in KICS:
            _, r = run(c, k)
            try:
                _, a = cone("k" + k, r["result"]["ra"], r["result"]["dec"], 0.012)
                print(k, len(a), flush=True)
            except (ValueError, OSError) as e:
                print(k, e, flush=True)
        items = []
        for h, doc in c.execute(
            "select id,doc from stacks where stamp<'2026-12-23T10:00:16' order by id"
        ):
            a = json.loads(doc)
            if not (
                len(a["frames"]) >= 6
                and 2 <= a["span"] <= 9
                and (ROOT / "runs" / (h + ".json")).is_file()
            ):
                continue
            run_doc = read(ROOT / "runs" / (h + ".json"))
            images = [x for l, x in run_doc["inputs"].items() if l.startswith("image")]
            if not (
                len(images) == len(a["frames"])
                and all((ROOT / "raw" / x["sha256"]).is_file() for x in images)
            ):
                continue
            pos = SkyCoord(a["ra"], a["dec"], unit="deg")
            items.append((abs(pos.galactic.b.deg), h, a, pos))
    kept = []
    positions = []
    for lat, h, a, pos in sorted(items):
        if any(pos.separation(v).deg < 0.15 for v in positions):
            continue
        try:
            sha, stars = cone(h, a["ra"], a["dec"], 0.044)
        except (ValueError, OSError) as e:
            print("Deferred", type(e).__name__, flush=True)
            if not kept:
                raise
            continue
        if (
            len(stars) >= 3000
            or sum(float(x["phot_g_mean_mag"]) < 18 for x in stars) < 8
        ):
            continue
        kept.append([h, sha])
        positions.append(pos)
        print(len(kept), round(lat, 1), len(stars), flush=True)
        if len(kept) == 48:
            break
    require(len(kept) >= 16, "few fields")
    save(OUT / "sky.json", kept)


def exposure(key):
    # Coadd only intact triples on the original 10-minute cadence grid.
    import zipfile
    from astropy.io import fits

    raw = fields.cutouts.read_digest(ROOT / "raw" / key)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        (member,) = z.infolist()
        require(member.file_size < 24000000, "large stamp")
        data = z.read(member)
    with fits.open(io.BytesIO(data), memmap=False) as hd:
        a = hd[1].data
        hdr = hd[1].header
        sec = int(hd[0].header["SECTOR"])
        require(
            sec in (40, 41, 53, 54, 55, 56) and abs(hdr["TIMEDEL"] * 144 - 1) < 1e-4,
            "cadence",
        )
        require(hdr["TUNIT5"] == hdr["TUNIT6"] == "e-/s", "units")
        t = a["TIME"].astype(float)
        y, e = [a[k].astype(float) for k in ["FLUX", "FLUX_ERR"]]
        ok = (
            (a["QUALITY"] == 0)
            & np.isfinite(t)
            & (np.isfinite(y) & np.isfinite(e) & (e > 0)).all((1, 2))
        )
        idx = np.arange(len(t) // 3 * 3).reshape(-1, 3)
        keep = ok[idx].all(1) & np.all(
            abs(np.diff(t[idx], axis=1) * 144 - 1) < 0.002, axis=1
        )
        i = idx[keep]
        t = t[i].mean(1)
        require(len(t) >= 750 and np.all(np.diff(t) > 0), "insufficient span")
        return (
            t - t[0],
            y[i].mean(1),
            np.sqrt(np.sum(e[i] ** 2, axis=1)) / 3,
            1 / 48,
            sec,
        )


def stars():
    prior = fields.native(ROOT)
    require(
        digest(prior) + " roster" in (HERE.parent / "joint22/seals.sha256").read_text(),
        "prior roster",
    )
    infos, bad = fields.cutouts.inputs(ROOT)
    require(not bad, "bad watch reports")
    old = json.loads(prior)
    # Require angular separation from the exact two committed test rosters.
    earlier = {}
    for report in (S / "watch").glob("*.json"):
        doc = json.loads(report.read_bytes())
        key = doc["inputs"].get("cut0014", {}).get("sha256")
        if key in infos and doc["created"] < "2026-12-19T18:37:00":
            earlier[key] = infos[key]["url"]
    previous = fields.old_roster(ROOT, earlier)
    require(
        digest(previous) + " transfer-roster"
        in (HERE.parent / "separation/seals.sha256").read_text(),
        "old fields",
    )
    forbidden = np.array(
        [fields.xyz(infos[k]["url"]) for k in old + json.loads(previous)]
    )
    found = []
    directions = []
    for k, v in sorted(infos.items()):
        if not v["url"].endswith(("=40", "=41", "=53", "=54", "=55", "=56")):
            continue
        x = fields.xyz(v["url"])
        lim = np.cos(np.deg2rad(5 / 60))
        if max(forbidden @ x) > lim or (
            directions and max(np.array(directions) @ x) > lim
        ):
            continue
        try:
            t, y, e, dt, sec = exposure(k)
        except (ValueError, FileNotFoundError):
            continue
        if fields.scene(np.median(y, 0), np.median(e, 0)) is None:
            continue
        found.append(k)
        directions.append(x)
        if len(found) == 256:
            break
    print("available", len(found))
    require(len(found) >= 64, "too few unused backgrounds")
    save(OUT / "stars.json", found[: len(found) // 32 * 32])


if __name__ == "__main__":
    OUT.mkdir(mode=0o700, exist_ok=True)
    {"sky": sky, "stars": stars}[sys.argv[1]]()
