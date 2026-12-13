"""Independent TESS archive analysis. The reference time solution comes only from Kepler."""

from common import *
from concurrent.futures import ThreadPoolExecutor
from programs import watch, notify
from archive import kbonus
from science import summarize, timefit, mad, isolated
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import median_filter
import io, zipfile, threading, traceback, shutil, fcntl
import transit

BASE = "https://mast.stsci.edu/tesscut/api/v0.1/"
REPORTS = DATA / "watch"
REPORTS.mkdir(exist_ok=True)


def extract(path, info):
    with zipfile.ZipFile(path) as z:
        name = next((n for n in z.namelist() if n.endswith(".fits")), None)
        if name is None:
            raise ValueError("empty cutout archive")
        if z.getinfo(name).file_size > 100 * 2**20:
            raise ValueError("oversized cutout")
        with fits.open(io.BytesIO(z.read(name))) as h:
            d = h[1].data
            use = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
            t = d["TIME"][use] + h[1].header["BJDREFI"] - 2454833
            im = d["FLUX"][use].astype(float)
            sec = int(h[0].header["SECTOR"])
            w = WCS(h[2].header)
            x, y = map(float, w.world_to_pixel_values(info["ra"], info["dec"]))
    yy, xx = np.indices(im.shape[1:])
    r = np.hypot(xx - x, yy - y)
    if r.min() > 0.8:
        raise ValueError("outside sector")
    stats = dict(sector=sec, used=0, neighbors=[], start=None, end=None)
    if len(t) < 80:
        return stats, None
    stats.update(start=round(float(t.min()), 5), end=round(float(t.max()), 5))
    outer = r > 3
    aperture = r < 1.6
    # Approximate a simultaneous linear PSF fit. No use of fold depths or phases.
    cols = [np.exp(-r * r / (2 * 0.72**2))]
    centres = [(x, y)]
    for n in info["neighbors"]:
        u, v = map(float, w.world_to_pixel_values(n["ra"], n["dec"]))
        if u < -0.25 or v < -0.25 or u > 8.25 or v > 8.25:
            continue
        if min(np.hypot(u - a, v - b) for a, b in centres) < 0.46:
            stats["unresolved"] = True
            continue
        centres.append((u, v))
        cols.append(np.exp(-((xx - u) ** 2 + (yy - v) ** 2) / (2 * 0.72**2)))
        stats["neighbors"].append(n["kic"])
        if len(cols) >= 7:
            break
    cols.extend([np.ones_like(r), xx - x, yy - y])
    keep = np.isfinite(im).mean(axis=0) > 0.95
    good = np.isfinite(im[:, keep]).all(axis=1)
    if keep.sum() < 25 or good.sum() < 80:
        return stats, None
    raw = im[good]
    t = t[good]
    values = raw[:, keep] @ np.linalg.pinv(np.stack(cols, axis=-1)[keep]).T
    ap_pixels = raw[:, aperture]
    ap = np.nansum(ap_pixels, axis=1) - np.isfinite(ap_pixels).sum(axis=1) * np.nanmedian(
        raw[:, outer], axis=1
    )
    curves = {}
    for label, flux in [
        ("aperture", ap),
        ("target", values[:, 0]),
        ("neighbor", values[:, 1] if len(centres) > 1 else None),
    ]:
        if flux is None or not np.isfinite(flux).all() or np.median(flux) <= 0:
            continue
        ok = flux > 0
        if ok.mean() < 0.9:
            continue
        # Break at downlinks so a rolling trend never jumps across a long gap.
        tx = t[ok]
        f = flux[ok]
        trend = np.zeros_like(f)
        for idx in np.split(np.arange(len(f)), np.flatnonzero(np.diff(tx) > 0.28) + 1):
            if len(idx) < 25:
                continue
            width = min(len(idx) // 2, int(1.5 / np.median(np.diff(tx[idx])))) | 1
            # Median on 15-minute bins is bounded even for 20-second sampling.
            if width > 151:
                group = ((tx[idx] - tx[idx[0]]) * 96).astype(int)
                b = np.bincount(group, weights=f[idx])
                cnt = np.bincount(group)
                bins = np.flatnonzero(cnt)
                trend[idx] = np.interp(
                    group,
                    bins,
                    median_filter(
                        b[bins] / cnt[bins],
                        min(145, len(bins) // 2 | 1),
                        mode="nearest",
                    ),
                )
            else:
                trend[idx] = median_filter(f[idx], width, mode="nearest")
        ix = trend > 0
        if ix.sum() < 60:
            continue
        tx = tx[ix]
        f = f[ix] / trend[ix]
        sd = mad(f)
        if not 0 < sd < 0.35:
            continue
        use = abs(f - 1) < max(0.04, 12 * sd)
        curves[label] = np.array(
            [tx[use], f[use], np.full(use.sum(), sd), f[use], np.full(use.sum(), sec)]
        )
        stats[label + "_noise"] = round(float(sd * 1e6), 2)
    stats.update(used=max([a.shape[1] for a in curves.values()] or [0]))
    return stats, curves


def ephemeris(s):
    return {key: s[key] for key in ["name", "period", "epoch", "hours"]}


def fold(arr, s):
    t, y = arr[:2]
    p, e, d = s["period"], s["epoch"], s["hours"] / 24
    x = ((t - e + 0.5 * p) % p - 0.5 * p) / d
    bins = np.digitize(x, np.linspace(-2, 2, 49))
    return [
        round(float((np.mean(y[bins == i]) - 1) * 1e6), 2)
        if np.any(bins == i)
        else None
        for i in range(1, 49)
    ]


def tess_dips(curves, known):
    # Bin to the Kepler cadence for the same duration and coverage checks.
    # Require a target fit and a separate positive aperture measurement.
    if not {"target", "aperture"} <= curves.keys():
        return []

    def bins(data):
        ix, pos = np.unique(np.floor(data[0] / 0.0204336), return_inverse=True)
        return ix, np.array(
            [np.bincount(pos, weights=y) / np.bincount(pos) for y in data]
        )

    t, x = bins(curves["target"])
    a, y = bins(curves["aperture"])
    _, i, j = np.intersect1d(t, a, return_indices=True)
    sub = x[:, i]
    sub[3] = y[1, j]
    return [
        dict(sector=e["quarter"], **{k: v for k, v in e.items() if k != "quarter"})
        for e in isolated(sub, known)
        if e["aperture"] and e["snr"] >= 10
    ]


def evaluate(info, paths):
    result = dict(sectors=[], tests=[], controls=[])
    ref = info.get("reference")
    a = None
    if "curve" in paths:
        with fits.open(paths["curve"]) as h:
            if str(h[0].header["KEPLERID"]) != str(info["kic"]):
                raise ValueError("wrong KIC")
            a = transit.series(h[1].data, "observed")
            result["profile"] = summarize(
                a, True, [] if str(info["kic"]) == "3239945" else info["planets"]
            )
        for s in info["planets"]:
            fit = timefit(a, s)
            if fit:
                result["controls"].append(fit)
    if ref and a is not None:
        timing = timefit(a, ref)
        if timing:
            result["fit"] = timing
            result["kepler_fold"] = fold(a, timing)
    else:
        timing = None
    for key in sorted(k for k in paths if k.startswith("cut")):
        stats, curves = extract(paths[key], info)
        if int(key[3:]) != stats["sector"]:
            raise ValueError("sector identity")
        result["sectors"].append(stats)
        if not timing and curves:
            result.setdefault("tess_dips", []).extend(
                tess_dips(curves, info["planets"])
            )
            # Test the aliases nominated by Kepler, without tuning them on TESS.
            for pair in info.get("pairs", []):
                for per in pair["periods"][:6]:
                    for label in ("target", "aperture"):
                        if label not in curves:
                            continue
                        key = f"{pair['first']} / {per} d / {label}"
                        rows = transit.events(
                            curves[label], per, pair["hours"] / 24, pair["first"]
                        )
                        result.setdefault("pair_windows", {}).setdefault(
                            key, []
                        ).extend(rows)
        if not curves or not timing:
            continue
        for label, arr in curves.items():
            events = transit.events(
                arr, timing["period"], timing["hours"] / 24, timing["epoch"]
            )
            stats[label] = transit.estimate(events)
            result.setdefault("events", {}).setdefault(label, []).extend(events)
        if "target" in curves:
            result.setdefault("_parts", []).append(curves["target"])
    if result.get("pair_windows"):
        result["pair_tests"] = [
            dict(signal=name, **transit.estimate(windows))
            for name, windows in result["pair_windows"].items()
        ]
    if timing:
        result["tests"] = [
            dict(method=k, **transit.estimate(v))
            for k, v in result.get("events", {}).items()
        ]
        parts = result.pop("_parts", [])
        if parts:
            data = np.hstack(parts)
            result["tess_fold"] = fold(data, timing)
            # Display the old fixed-time check as a sensitivity diagnostic, never select by S/N.
            result["prior"] = transit.estimate(
                transit.events(
                    data[:, np.argsort(data[0])],
                    ref["period"],
                    ref["hours"] / 24,
                    ref["epoch"],
                )
            )
    return result


def source():
    names = ["science.py", "monitor.py", "evidence.py"]
    files = [HERE / n for n in names] + fb.SOURCES
    return archive_sources(files)


def verify(digest):
    d = fb.read(REPORTS / (digest + ".json"))
    if fb.versions() != d["versions"]:
        raise ValueError("dependencies changed")
    for name, x in d["source"].items():
        if sha(DATA / "versions" / fb.identity(d["source"]) / name) != x:
            raise ValueError("archived code changed")
    actual = evaluate(d["info"], fb.files(d["inputs"]))
    if fb.identity(actual) != fb.identity(d["result"]):
        raise ValueError("changed watch results")
    print("Recomputed watch report", d["info"]["kic"], digest)


def info_for(c, k):
    row = c.execute("select * from stars where kic=?", (k,)).fetchone()
    info = {key: row[key] for key in ("kic", "ra", "dec", "mag")}
    info["planets"] = json.loads(row["planets"])
    info["neighbors"] = []
    if not hasattr(info_for, "cat"):
        with fits.open(ROOT / "selection/source.fits") as h:
            info_for.cat = [
                np.array(h[1].data[n]) for n in ("ra", "dec", "phot_g_mean_mag", "kic")
            ]
    x, y, g, kic = info_for.cat
    sep = 3600 * np.hypot(
        (x - row["ra"]) * np.cos(np.deg2rad(row["dec"])), y - row["dec"]
    )
    sel = np.where(
        (sep > 1) & (sep < 88) & np.isfinite(g) & (g < (row["mag"] or 16) + 2)
    )[0]
    for j in sel[np.argsort(g[sel])[:12]]:
        info["neighbors"].append(
            dict(
                kic=int(kic[j]),
                ra=float(x[j]),
                dec=float(y[j]),
                mag=round(float(g[j]), 2),
                distance=round(float(sep[j]), 2),
            )
        )
    current = c.execute(
        """SELECT records.id,review,period,json_extract(checks.summary,'$.lead') AS lead
      FROM records LEFT JOIN checks ON checks.id=records.id AND checks.kind='gpu'
      WHERE name=? AND records.id NOT IN (SELECT id FROM screens WHERE kic=?) ORDER BY stamp DESC LIMIT 1""",
        ("KIC " + str(k), k),
    ).fetchone()
    if current and (current["review"] or int(k) in fb.CONTROL or current["lead"]):
        d = fb.read(fb.resolve(current["id"]))
        r = d["result"]
        if current["lead"] and not current["review"]:
            s = json.loads(
                c.execute(
                    "select summary from checks where id=? and kind='gpu'",
                    (current["id"],),
                ).fetchone()[0]
            )["best"]
            info["reference"] = dict(
                name="GPU lead",
                period=s["period"],
                epoch=s["epoch"],
                hours=s["duration"] * 24,
            )
        elif "period" in r:
            info["reference"] = dict(
                name="Kepler dip",
                period=r["period"],
                epoch=r["epoch"],
                hours=r["hours"],
            )
        info["run"] = current["id"]
    else:
        row = c.execute("select payload from profiles where kic=?", (k,)).fetchone()
        prof = json.loads(row[0]) if row else {}
        if prof.get("extended"):
            ext = prof["extended"]
            info["reference"] = dict(
                name="Extended period",
                period=ext["period"],
                hours=ext["hours"],
                epoch=ext["epoch"],
            )
        elif prof.get("flag"):
            info["pairs"] = [
                dict(
                    pair,
                    hours=next(
                        e["hours"] for e in prof["events"] if e["day"] == pair["first"]
                    ),
                )
                for pair in prof.get("review_pairs", [])[:4]
            ]
        elif info["planets"]:
            info["reference"] = ephemeris(info["planets"][0])
    return info


def process(c, k, force=False):
    k = str(k)
    row = c.execute("select * from watchlist where kic=?", (k,)).fetchone()
    initial_priority = row["urgent"]
    old = c.execute("select digest from visits where kic=?", (k,)).fetchone()
    past = fb.read(REPORTS / (old[0] + ".json")) if old else None
    star = c.execute("select ra,dec from stars where kic=?", (k,)).fetchone()
    coords = f"ra={star[0]:.6f}&dec={star[1]:.6f}"
    item = get(BASE + "sector?" + coords, "text", refresh=bool(past))
    sectors = sorted(
        set(
            int(t["sector"])
            for t in json.loads((RAW / item["sha256"]).read_bytes())["results"]
        )
    )
    added = set(sectors) - set(past["available"] if past else [])
    high = bool(row["urgent"] >= 10 or force)
    # Recrawl inexpensive metadata for the wider list. Analyze changed sectors and focused targets.
    latest = (
        c.execute("select max(sector) from strips").fetchone()[0]
        if c.execute(
            "select 1 from sqlite_master where type='table' and name='strips'"
        ).fetchone()
        else None
    )
    # A sector can grow in place during successive downlinks. The list of
    # sector numbers alone cannot tell us whether the cutout is complete.
    growing = {n for n in sectors if latest and latest - 1 <= n <= latest}
    interval = (6 if growing else 24) * 3600 if high else 30 * 86400
    deep = high or (past and added)
    oldcuts = [a["sector"] for a in past["result"]["sectors"]] if past else []
    info = (
        info_for(c, k)
        if deep
        else dict(kic=k, ra=star[0], dec=star[1], planets=[], neighbors=[])
    )
    if (
        past
        and not added
        and not (high and growing)
        and (not high or (set(sectors) <= set(oldcuts) and info == past["info"]))
        and not force
    ):
        with c:
            c.execute(
                "update watchlist set last=?,next=?,attempts=0,error=null where kic=?",
                (utc(), time.time() + interval, k),
            )
        return
    inputs = {"manifest": item}
    if deep:
        inputs["curve"] = get(kbonus(k))
        if info.get("reference"):
            from evidence import register

            register(c, info, inputs["curve"])
        def cutout(n):
            if shutil.disk_usage(ROOT).free < 120 * 2**30:
                raise OSError("Disk reserve")
            url = BASE + f"astrocut?{coords}&x=9&y=9&units=px&sector={n}"
            return f"cut{n:04d}", get(url, "zip", refresh=n in growing)

        # Input order is part of the scientific replay. Never publish partial visits.
        with ThreadPoolExecutor(max_workers=2) as pool:
            inputs.update(pool.map(cutout, sectors))
    result = evaluate(info, fb.files(inputs))
    doc = dict(
        created=utc(),
        source=source(),
        versions=fb.versions(),
        info=info,
        inputs=inputs,
        result=result,
        available=sectors,
    )
    digest = fb.identity(doc)
    write_json(REPORTS / (digest + ".json"), doc)
    target = next((r for r in result["tests"] if r["method"] == "target"), {})
    with c:
        # Acquire write lock first so a concurrent focus() cannot be buried.
        if not high:
            changed = c.execute(
                "update watchlist set last=?,next=?,attempts=0,error=null where kic=? and urgent=?",
                (utc(), time.time() + interval, k, initial_priority),
            ).rowcount
            if not changed:
                return
        else:
            c.execute(
                "update watchlist set last=?,next=?,attempts=0,error=null where kic=?",
                (utc(), time.time() + interval, k),
            )
        c.execute(
            "insert or replace into visits values(?,?,?,?,?,?,?)",
            (
                k,
                digest,
                utc(),
                len(sectors),
                sum(s["used"] for s in result["sectors"]),
                target.get("snr"),
                json.dumps(result.get("fit")),
            ),
        )
        if result.get("tess_dips"):
            notify(
                c,
                k,
                "TESS dips",
                f"{len(result['tess_dips'])} isolated TESS events need inspection",
                digest + "-tess",
            )
        if past and added:
            useful = [
                s["sector"]
                for s in result["sectors"]
                if s["sector"] in added and s["used"] > 0
            ]
            if useful:
                notify(
                    c,
                    k,
                    "New observations",
                    "Usable new TESS sectors " + ", ".join(map(str, useful)),
                    digest,
                )
        if high and result["sectors"] and (not past or not oldcuts):
            notify(
                c,
                k,
                "Archive check",
                f"{len(result['sectors'])} TESS sectors processed",
                digest,
            )
    print(
        k,
        len(sectors),
        "sectors",
        len(result["sectors"]),
        "processed",
        target.get("snr"),
        flush=True,
    )


def inventory():
    c = connect()
    while True:
        try:
            scans = c.execute("select count(*) from program_runs").fetchone()[0]
            checked = c.execute(
                "select count(*) from watchlist where last is not null and urgent<10"
            ).fetchone()[0]
            row = c.execute(
                """select kic from watchlist where urgent<10 and last is null and next<=?
                order by urgent desc,next,added limit 1""",
                (time.time(),),
            ).fetchone()
            if (
                row
                and checked * 9 < scans
                and shutil.disk_usage(ROOT).free > 120 * 2**30
            ):
                try:
                    process(c, row["kic"])
                except Exception as e:
                    traceback.print_exc()
                    with c:
                        c.execute(
                            "update watchlist set error=?,attempts=attempts+1,next=? where kic=? and urgent<10",
                            (str(e)[:200], time.time() + 1800, row["kic"]),
                        )
        except Exception:
            traceback.print_exc()
        time.sleep(12)


def main():
    c = connect()
    if len(sys.argv) > 1:
        if sys.argv[1] == "verify":
            return verify(sys.argv[2])
        return process(c, sys.argv[1], True)
    lock = (DATA / "watch.lock").open("w")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    state = dict(
        lane="watch", since=utc(), state="Starting", target="", done=0, retries=0
    )

    def beat():
        while True:
            try:
                write_json(DATA / "watch.json", dict(state, utc=utc()))
            except OSError:
                pass
            time.sleep(5)

    threading.Thread(target=beat, daemon=True).start()
    with c:
        c.execute("""update watchlist set next=min(next,unixepoch(last)+86400)
          where urgent>=10 and last is not null and attempts=0""")
    # Cheap sector inventory continues while the deep worker is busy downloading pixels.
    threading.Thread(target=inventory, daemon=True).start()
    last = 0
    while True:
        with c:
            # Acquire the writer before opening the read cursor. A concurrent
            # commit otherwise prevents SQLite upgrading this WAL snapshot.
            c.execute("begin immediate")
            for x in c.execute("""SELECT r.name,r.id FROM records r LEFT JOIN alternates t ON t.id=r.id
             WHERE r.source='kepler' AND (r.review=1 OR t.id IS NOT NULL)"""):
                k = x["name"].split()[1]
                watch(c, k, "Signal for review", 100)
                notify(
                    c,
                    k,
                    "Follow-up",
                    "Periodic signal passed to independent checks",
                    x["id"],
                )
        if time.time() - last > 240:
            import subprocess

            last = time.time()
            if (
                int(subprocess.check_output(["du", "-sb", str(ROOT)]).split()[0])
                >= 179 * 2**30
                or shutil.disk_usage(ROOT).free < 120 * 2**30
            ):
                state.update(state="Storage pause", target="")
                time.sleep(250)
                continue
        # Ten per cent of dispatches for low priority refreshes, with immediate priority for new signals.
        row = c.execute(
            "select * from watchlist where (urgent>=10 or last is not null) and next<=? order by urgent desc,next,added limit 1",
            (time.time(),),
        ).fetchone()
        if not row:
            state.update(state="Waiting", target="")
            time.sleep(12)
            continue
        k = row["kic"]
        state.update(state="Processing", target="KIC " + k)
        try:
            process(c, k)
            state.update(done=state["done"] + 1)
        except Exception as e:
            traceback.print_exc()
            with c:
                c.execute(
                    "update watchlist set attempts=attempts+1, error=?,next=? where kic=?",
                    (
                        str(e)[:200],
                        time.time() + min(86400, 300 * 2 ** min(row["attempts"], 9)),
                        k,
                    ),
                )
        time.sleep(8)


if __name__ == "__main__":
    main()
