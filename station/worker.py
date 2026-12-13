"""One locked consumer per lane. Incomplete tasks are eligible again after a restart."""

import contextlib
import datetime
import fcntl
import io
import math
import shutil
import subprocess
import threading
import traceback

from common import *
import motion, transit
from archive import KOI, TCE, kbonus
from astropy.io import fits
import numpy as np

CAT = ROOT / "selection/source.fits"
CAT_URL = "https://archive.stsci.edu/hlsps/kbonus-bkg/catalogs/hlsp_kbonus-bkg_kepler_kepler_source-catalog_kepler_v1.0_cat.fits"


def seed(c, lane):
    pos = c.execute("SELECT pos FROM cursor WHERE lane=?", (lane,)).fetchone()
    i = pos[0] if pos else 0
    if lane == "kepler" and not pos:
        if not CAT.exists():
            raise ValueError("Waiting for KBONUS source catalog")
        with fits.open(CAT) as f:
            f.verify("exception")
            d = f[1].data
            if len(d) != 606900 or CAT.stat().st_size != 159022080:
                raise ValueError("Incomplete source list")
            k = d["kic"]
            pattern = (
                np.asarray(d["psf_avail"], dtype="S18").view("u1").reshape(-1, 18) == 49
            )
            train = pattern[:, :12].sum(1)
            later = pattern[:, 12:].sum(1)
            g = d["phot_g_mean_mag"]
            psf = d["psffrac"]
            crowd = d["crowdsap"]
            valid = (
                (k > 0)
                & (train >= 4)
                & (later >= 2)
                & np.char.startswith(np.asarray(d["fname"], dtype="S28"), b"kic-")
            )
            known = np.unique(
                np.concatenate(
                    [
                        transit.catalog(RAW / get(url, "csv")["sha256"])[1][:, 2]
                        for url in (KOI, TCE)
                    ]
                )
            )
            rank = (
                train
                + 2 * later
                + np.nan_to_num(3 * psf + 2 * crowd - 0.4 * abs(g - 15), nan=-3)
                - 25 * np.isin(k, known)
            )
            rows = sorted(
                ((int(k[j]), round(float(rank[j]), 3)) for j in np.where(valid)[0]),
                key=lambda a: -a[1],
            )
        write_json(
            DATA / "catalog.json",
            dict(url=CAT_URL, sha256=sha(CAT), eligible=len(rows), total=len(d)),
        )
        with c:
            c.executemany(
                "INSERT OR IGNORE INTO jobs(lane,key,rank,args) VALUES('kepler',?,?,'{}')",
                ((str(x), s) for x, s in rows),
            )
            c.execute("INSERT INTO cursor VALUES(?,?)", (lane, len(rows)))
    if lane != "ztf":
        return
    count = c.execute(
        "SELECT count(*) FROM jobs WHERE lane='ztf' AND finished IS NULL AND due<=? AND rank<=20",
        (time.time(),),
    ).fetchone()[0]
    if count > 2:
        return
    with c:
        if not pos:
            p = dict(ra=170.897, dec=4.645, date="2021-03-02", size=0.44)
            push(c, lane, fieldkey(p), 49, p)
        # Opposition fields. Vary longitude, latitude and year on successive passes.
        for j in range(i, i + 4):
            start = datetime.date(2021 + (j // 72) % 4, 1, 1) + datetime.timedelta(
                days=(j % 72) * 5
            )
            lon = math.radians(100 + 360 * start.timetuple().tm_yday / 365.25 + 30)
            ra = math.degrees(math.atan2(0.9175 * math.sin(lon), math.cos(lon))) % 360
            dec = (
                math.degrees(math.asin(0.3978 * math.sin(lon)))
                + ((j // 288 * 7) % 19 - 9) * 0.55
            )
            p = dict(
                ra=round(ra, 4), dec=round(dec, 4), date=start.isoformat(), size=0.36
            )
            if j == 0:
                p = dict(ra=170.34, dec=5.07, date="2021-01-26", size=0.36)
            push(c, "ztf", "survey " + str(j), 2 - j * 1e-6, p)
        c.execute("INSERT OR REPLACE INTO cursor VALUES(?,?)", (lane, i + 4))


def run(c, lane, key, p):
    if lane == "gpu":
        import gpu

        return gpu.check(c, key)
    if lane in ("vet", "orbits"):
        import follow

        if lane == "orbits":
            return follow.orbits(c, key)
        return follow.check(c, **p)
    if lane == "confirm":
        k = int(key)
        inputs = {
            "koi": get(KOI, "csv"),
            "tce": get(TCE, "csv"),
            "curve": get(kbonus(k)),
        }
        import hashlib

        screen = json.loads(
            c.execute("SELECT doc FROM screens WHERE id=?", (p["screen"],)).fetchone()[
                0
            ]
        )["result"]
        with (RAW / inputs["curve"]["sha256"]).open("rb") as f:
            if hashlib.sha256(f.read(screen["bytes"])).hexdigest() != screen["sha256"]:
                raise ValueError("Light curve changed since GPU pass")
        p = dict(kic=k, mode="observed", screen=p["screen"])
    else:
        survey = key.startswith("survey")
        q = dict(p, date=p.get("start", p["date"]))
        # A valid IRSA table with headers but no rows is a normal empty field.
        meta = get(motion.query(q, 60 if survey or "start" in p else 1), "table")
        if not (RAW / meta["sha256"]).open().readline().startswith("in_row_id,"):
            raise ValueError("Unexpected ZTF response")
        data = RAW / meta["sha256"]
        nights = motion.nights(data)
        if survey:
            with c:
                for n, day in enumerate(nights[:8]):
                    q = dict(p, start=p["date"], date=day)
                    push(c, "ztf", fieldkey(q), 20 - n, q)
            return
        if p["date"] not in nights:
            return
        inputs = {"metadata": meta}
        imgs = list(motion.images(data, p))
        if not imgs:
            raise ValueError("No ZTF exposures")
        for i, url in enumerate(imgs):
            inputs[f"image{i}"] = get(url)
        h = fits.getheader(RAW / inputs[f"image{(len(imgs) - 1) // 2}"]["sha256"])
        inputs["jpl"] = get(motion.jpl(p, motion.midtime(h)), "json")
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        fb.save(p, inputs)
    print(output.getvalue().strip(), flush=True)
    with c:
        index(c, fb.resolve(output.getvalue().split()[0]))


def worker(lane):
    lock = (DATA / (lane + ".lock")).open("w")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    c = connect()
    state = {"lane": lane, "state": "Starting", "target": "", "since": utc(), "done": 0}

    def beat():
        while True:
            try:
                write_json(DATA / (lane + ".json"), dict(state, utc=utc()))
            except OSError:
                pass
            time.sleep(5)

    threading.Thread(target=beat, daemon=True).start()
    last = 0
    while True:
        if lane in ("confirm", "ztf", "vet") and time.time() - last > 180:
            last = time.time()
            used = int(subprocess.check_output(["du", "-sb", str(ROOT)]).split()[0])
            free = shutil.disk_usage(ROOT).free
            if min(180 * 2**30 - used, free - 120 * 2**30) < 2**30:
                state.update(state="Storage pause", target="Review disk budget")
                time.sleep(190)
                continue
        seed(c, lane)
        # ZTF jobs vary widely in cost. Limit new field tickets, keep follow-up independent.
        if lane == "ztf":
            credit = c.execute(
                "select pos from cursor where lane='coverage'"
            ).fetchone()
            used = c.execute("select pos from cursor where lane='fields'").fetchone()
            budget = 3 * ((credit[0] if credit else 0) // 17 + 1)
            # Alternate on attempts, so a failed field cannot monopolize the worker.
            turn = c.execute(
                "select pos from cursor where lane='field_attempts'"
            ).fetchone()
            take_field = (used[0] if used else 0) < budget and (
                turn[0] if turn else 0
            ) % 3 == 2
            condition = "rank<=20" if take_field else "rank>20"
            job = c.execute(
                "select * from jobs where lane='ztf' and finished is null and due<=? and "
                + condition
                + " order by rank desc limit 1",
                (time.time(),),
            ).fetchone()
            if not job and (used[0] if used else 0) < budget:
                job = c.execute(
                    "select * from jobs where lane='ztf' and finished is null and due<=? order by rank desc limit 1",
                    (time.time(),),
                ).fetchone()
        else:
            job = c.execute(
                "SELECT * FROM jobs WHERE lane=? AND finished IS NULL AND due<=? ORDER BY rank DESC LIMIT 1",
                (lane, time.time()),
            ).fetchone()
        if not job:
            state.update(state="Waiting", target="")
            time.sleep(12)
            continue
        key = job["key"]
        p = json.loads(job["args"])
        label = dict(
            confirm="KIC " + key,
            kepler="KIC " + key,
            ztf=p.get("date", key),
            gpu=key[:12],
            vet=p.get("kind", "") + " " + p.get("id", "")[:12],
            orbits=key[:12],
        )[lane]
        state.update(state="Processing", target=label, began=utc())
        print(lane, label, flush=True)
        try:
            if lane == "ztf":
                with c:
                    c.execute(
                        "insert into cursor values('field_attempts',1) on conflict(lane) do update set pos=pos+1"
                    )
            run(c, lane, key, p)
            with c:
                if lane == "ztf" and job["rank"] <= 20:
                    c.execute(
                        "insert into cursor values('fields',1) on conflict(lane) do update set pos=pos+1"
                    )
                c.execute(
                    "UPDATE jobs SET finished=?,error=NULL WHERE lane=? AND key=?",
                    (time.time(), lane, key),
                )
            state.update(done=state["done"] + 1, state="Ready", target="")
            time.sleep(dict(ztf=8, kepler=1, vet=4).get(lane, 0.1))
        except Exception as e:
            traceback.print_exc()
            wait = min(86400, 180 * 2 ** min(job["attempts"], 9))
            if "503" in str(e) or "429" in str(e):
                wait = max(900, wait)
            with c:
                c.execute(
                    "UPDATE jobs SET error=?,attempts=attempts+1,due=?,rank=rank-0.2 WHERE lane=? AND key=?",
                    (str(e)[:320], time.time() + wait, lane, key),
                )
            state.update(state="Retry scheduled", target=label)
            time.sleep(60 if "503" in str(e) or "429" in str(e) else 5)


if __name__ == "__main__":
    if sys.argv[1] == "sync":
        c = connect()
        sync(c)
        seed(c, "kepler")
    else:
        worker(sys.argv[1])
