"""Broad exploratory search over retained observations. No scheduling or promotion writes."""

import hashlib
import io
import json
import math
import sqlite3
import subprocess
import time
import traceback
import zlib
from contextlib import closing
from functools import lru_cache

import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits

from common import DATA, HERE, fb, sha, utc
import gpu
import k2
import pulse_v2 as pulse
import reservoir as store
import screen

VERSION = fb.identity(
    {
        f: sha(HERE / f)
        for f in (
            "context_search.py",
            "pulse_v2.py",
            "k2.py",
            "gpu.py",
            "pulse_bank.py",
            "screen.py",
        )
    }
)


def scatter(y):
    d = np.diff(y)
    return float(1e6 * 1.4826 * np.median(abs(d - np.median(d))) / math.sqrt(2))


def roll(a, raw):
    """Motion decorrelation using unseen two-day blocks, separately on each side of the time split."""
    with fits.open(io.BytesIO(raw), memmap=False) as hd:
        data = hd[1].data
        t = data["TIME"].astype(float)
        ok = np.flatnonzero(np.isfinite(t))
        idx = ok[np.argsort(t[ok])]
        take = idx[np.searchsorted(t[idx], a[0])]
        if not np.array_equal(t[take], a[0]):
            raise ValueError("Mismatched cadence")
        xy = np.column_stack(
            [data[k][take] for k in ("POS_CORR1", "POS_CORR2")]
        ).astype(float)
    out = a.copy()
    mapped = 0
    levels = []
    blocks = np.floor((a[0] - a[0, 0]) / 2).astype(int) % 2
    for half in (0, 1):
        side = a[4] == half
        good = side & np.isfinite(xy).all(axis=1)
        for fold in (0, 1):
            fit = good & (blocks != fold)
            test = good & (blocks == fold)
            if fit.sum() < 180 or test.sum() < 60:
                continue
            center = np.median(xy[fit], axis=0)
            p = xy - center
            # Reject extreme pointing excursions before estimating the roll direction.
            fit &= np.linalg.norm(p, axis=1) <= np.quantile(
                np.linalg.norm(p[fit], axis=1), 0.99
            )
            axis = np.linalg.eigh(p[fit].T @ p[fit])[1][:, -1]
            s = p @ axis
            order = np.flatnonzero(fit)[np.argsort(s[fit])]
            cells = np.array_split(order, min(16, len(order) // 12))
            x = np.array([np.median(s[g]) for g in cells])
            if np.min(np.diff(x)) <= 0:
                continue
            trend = np.array([np.median(a[1, g]) for g in cells])
            test &= (s >= x[0]) & (s <= x[-1])
            out[1, test] -= np.interp(s[test], x, trend) - np.median(a[1, fit])
            mapped += int(test.sum())
        levels.append(
            dict(before_ppm=scatter(a[1, side]), after_ppm=scatter(out[1, side]))
        )
    apply = levels[0]["after_ppm"] < levels[0]["before_ppm"]
    return (out if apply else a.copy()), dict(
        coverage=mapped / a.shape[1], early=levels[0], late=levels[1], applied=apply
    )


def isolated(a):
    z = pulse.scores(a)
    hits = []
    for hit in pulse.transients(a, z):
        if not hit["sap"] or abs(hit["contrast"]) < 7:
            continue
        pos = int(round((hit["day"] - a[0, 0]) / pulse.STEP))
        kernel = pulse.BANK.index((hit["width"], hit["shape"]))
        away = np.abs(np.arange(z.shape[1]) - pos) > 3 * hit["width"] / pulse.STEP
        comp = np.sign(hit["contrast"]) * z[kernel, away]
        comp = comp[np.isfinite(comp)]
        if not len(comp):
            continue
        hit["next_contrast"] = float(max(comp))
        if max(comp) < 0.8 * abs(hit["contrast"]):
            # Retain measured samples for independent review of the shape and aperture sign.
            w = hit["width"]
            around = np.flatnonzero(abs(a[0] - hit["day"]) < 2.5 * w)
            hit["samples"] = a[[0, 1, 3]][
                :, around[:: max(1, math.ceil(len(around) / 120))]
            ].T.tolist()
            hits.append(hit)
    return hits


def curve(db, mission, k, raw, origin):
    if mission == "k2":
        meta, a = k2.unpack(origin, raw)
        if a is None or min(np.sum(a[4] == i) for i in (0, 1)) < 250:
            return dict(**meta, skip="coverage")
        a, correction = roll(a, raw)
        early = a[4] == 0
        peaks, _, _ = gpu.survey(a[:, early], 0.7, 10)
        a[4] = np.where(early, 1, 15)
        fit = gpu.refine(a, peaks)
        period = fit["best"]["period"]
        # Keep possible thruster aliases visible, including those also seen on the raw aperture.
        ratio = period / (5.88 / 24)
        for group in (early, ~early):
            a[3, group] = a[3, group] / np.median(a[3, group]) - 1
        return dict(
            **meta,
            correction=correction,
            period=period,
            train=fit["training"],
            later=fit["holdout"],
            roll_alias=bool(abs(ratio - round(ratio)) < period / np.ptp(a[0])),
            events=isolated(a),
        )
    arrays = []
    _, ra, dec, _ = screen.unpack(k, raw, lambda h, d: arrays.append(pulse.series(d)))
    a = arrays[0]
    if a.shape[1] < 400:
        return dict(skip="coverage")
    record = db.execute(
        """select gaia,links,bucket,(select json_extract(doc,'$.result.period') from screens
          where kic=coverage.kic order by rowid desc limit 1) from coverage where kic=?""",
        (k,),
    ).fetchone()
    g, links, bucket, p = record or (None, "[]", None, None)
    aliases = []
    for item in json.loads(links or "[]"):
        ref = item.get("period")
        if not ref or not p or ref <= 0:
            continue
        ratio = p / ref
        harmonic = min(
            [1, 2, 3, 4, 0.5, 1 / 3, 0.25, 2 / 3, 1.5], key=lambda h: abs(ratio / h - 1)
        )
        if abs(ratio / harmonic - 1) < 0.001:
            aliases.append(dict(**item, ratio=harmonic))
    return dict(
        name="KIC " + k,
        ra=ra,
        dec=dec,
        period=p,
        gaia=g,
        bucket=bucket,
        aliases=aliases,
        events=isolated(a),
    )


def vector(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)], axis=-1)


class SkyIndex:
    """Shortlist angular neighbours only. Epoch and beam differences preclude an identity claim."""

    def __init__(self, rows):
        self.labels = []
        coords = []
        for key, ra, dec in rows:
            if ra is None or dec is None or not (0 <= ra < 360 and -90 <= dec <= 90):
                continue
            self.labels.append(key)
            coords.append(vector(ra, dec))
        self.tree = cKDTree(np.array(coords)) if coords else None

    def near(self, ra, dec, radius):
        if self.tree is None:
            return []
        p = vector(ra, dec)
        ids = self.tree.query_ball_point(p, np.radians(radius / 3600))
        return sorted(
            [
                dict(
                    target=self.labels[i],
                    arcsec=round(
                        float(
                            np.degrees(
                                2 * np.arcsin(np.linalg.norm(self.tree.data[i] - p) / 2)
                            )
                            * 3600
                        ),
                        3,
                    ),
                )
                for i in ids
            ],
            key=lambda r: r["arcsec"],
        )[:8]


@lru_cache(maxsize=1)
def catalog(hour):
    with closing(store.read(store.DB)) as db:
        refs = db.execute("""select lane,target,digest from lab_result where lane in
         ('Companions','Fading','Infrared') order by stamp desc limit 30000""").fetchall()
    rows = []
    for lane, k, h in refs:
        try:
            row = fb.read(DATA / "lab" / (h + ".json"))["evidence"]["row"]
            rows.append((lane + " " + k, float(row["ra"]), float(row["dec"])))
        except (KeyError, TypeError, OSError, ValueError):
            continue
    return SkyIndex(rows)


def motion(rows):
    """Fit independent Rubin visit positions, never stacked alert centroids or two-site parallaxes."""
    if len(rows) < 3:
        return []
    ids, visits, dates, ra, dec = zip(*rows)
    t, a, d = map(np.array, (dates, ra, dec))
    xyz = vector(a, d)
    tree = cKDTree(xyz)
    out = []
    for i in range(len(t)):
        ix = np.asarray(tree.query_ball_point(xyz[i], np.radians(0.35)))
        h = (t[ix] - t[i]) * 24
        use = (h > 0.03) & (h < 10)
        ix, h = ix[use], h[use]
        if len(ix) < 2 or len(ix) > 96 or abs(d[i]) > 85:
            continue
        x = ((a[ix] - a[i] + 180) % 360 - 180) * 3600 * np.cos(np.radians(d[i]))
        y = (d[ix] - d[i]) * 3600
        for j in np.flatnonzero((h > 0.25) & (np.hypot(x, y) > 3)):
            speed = np.hypot(x[j], y[j]) / h[j]
            if not 1.5 < speed < 400:
                continue
            frac = h / h[j]
            err = np.hypot(x - frac * x[j], y - frac * y[j])
            matches = np.flatnonzero((frac > 0.12) & (frac < 0.88) & (err < 0.8))
            for m in matches:
                seq = [i, ix[m], ix[j]]
                if len(set(visits[n] for n in seq)) != 3:
                    continue
                out.append(
                    dict(
                        sources=[ids[n] for n in seq],
                        span_hours=float(h[j]),
                        arcsec_hour=float(speed),
                        residual=float(err[m]),
                    )
                )
    return out


def source_rows(rows):
    for p in rows:
        if (
            p.get("ssObjectId")
            or p.get("centroid_flag")
            or p.get("isDipole")
            or p.get("isNegative")
        ):
            continue
        try:
            withdrawn = p.get("timeWithdrawnMjdTai")
            if withdrawn is not None and math.isfinite(float(withdrawn)):
                continue
            t, ra, dec = map(
                float, (p["midpointMjdTai"], p["ra"], p.get("decl", p.get("dec")))
            )
            if (
                50000 < t < 100000
                and 0 <= ra < 360
                and -90 <= dec <= 90
                and p.get("visit")
                and p.get("diaSourceId")
                and float(p.get("snr", 0)) >= 5
                and float(p.get("reliability", 0)) >= 0.5
            ):
                yield (str(p["diaSourceId"]), str(p["visit"]), t, ra, dec)
        except (KeyError, ValueError, TypeError):
            continue


def init(db):
    db.executescript("""
      create table if not exists offsets(source text primary key,n integer);
      create table if not exists findings(kind text,k text,stamp text,digest text,score real,doc text,
            version text,primary key(kind,k));
      create index if not exists score on findings(kind,score desc);
      create table if not exists positions(id text primary key,visit text,t real,ra real,dec real);
      create index if not exists epoch on positions(t);
      create table if not exists objects(feed text,k text,ra real,dec real,observed int,primary key(feed,k));
      create index if not exists cone on objects(feed,dec);
      create table if not exists counts(name text primary key,n int);
      create table if not exists epochs(kind text,k text,day real,sign int,width real);
      create index if not exists coincidence on epochs(kind,day);
    """)


def count(c, key, value=1):
    c.execute(
        "insert into counts values(?,?) on conflict(name) do update set n=n+excluded.n",
        (key, int(value)),
    )


def save(c, kind, key, h, score, doc):
    c.execute(
        "insert or replace into findings values(?,?,?,?,?,?,?)",
        (kind, key, utc(), h, float(score), json.dumps(doc, allow_nan=False), VERSION),
    )


def checked(blob, digest):
    raw = zlib.decompress(blob)
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("Changed archive input")
    return raw


def alert(c, index, feed, row, cat):
    _, k, h, ra, dec, t, blob = row
    raw = checked(blob, h)
    count(c, "packets")
    if not t:
        return
    other = "rubin" if feed == "ztf" else "ztf"
    links = cat.near(ra, dec, 6)
    obj = c.execute(
        """select k,ra,dec from objects where feed=? and dec between ? and ?
         and abs(observed-?)<=86400""",
        (other, dec - 2 / 3600, dec + 2 / 3600, t),
    ).fetchall()
    pairs = SkyIndex(obj).near(ra, dec, 2)
    c.execute(
        "insert into objects values(?,?,?,?,?) on conflict(feed,k) do update set ra=excluded.ra,dec=excluded.dec,observed=excluded.observed where excluded.observed>=observed",
        (feed, k, ra, dec, t),
    )
    ids = [k]
    if feed == "rubin":
        packet = json.loads(raw)
        sources = list(
            source_rows((packet.get("alert") or {}).get("diaSourcesList") or [])
        )
        c.executemany("insert or ignore into positions values(?,?,?,?,?)", sources)
        ids = [s[0] for s in sources[-40:]]
    catalogued = []
    for key in ids:
        match = index.execute(
            """select companion,json_extract(check_doc,'$.matches'),digest
            from fresh_alerts where feed=? and id=?""",
            ("ZTF" if feed == "ztf" else "Rubin", key),
        ).fetchone()
        if match:
            catalogued.append(
                dict(
                    id=key,
                    companions=json.loads(match[0] or "[]"),
                    skybot=json.loads(match[1]) if match[1] else None,
                    digest=match[2],
                )
            )
    if links or catalogued:
        count(c, "linked")
        save(
            c,
            "association",
            feed + " " + k,
            h,
            2 if links else 1,
            dict(sky=links, broker=catalogued, ra=ra, dec=dec, observed=t),
        )
    for o in pairs:
        key = " ".join(sorted((k, o["target"])))
        if not c.execute(
            "select 1 from findings where kind='pair' and k=?", (key,)
        ).fetchone():
            count(c, "pairs")
            save(
                c,
                "pair",
                key,
                h,
                2 - o["arcsec"],
                dict(ra=ra, dec=dec, observed=t, other=o, sky=links),
            )


def tracklets(c):
    dates = c.execute(
        "select distinct cast(t-0.5 as int) from positions order by 1 desc limit 8"
    ).fetchall()
    for (day,) in dates:
        rows = c.execute(
            "select * from positions where t>=? and t<? order by t desc limit 8000",
            (day + 0.5, day + 1.5),
        ).fetchall()
        rows.reverse()
        ident = fb.identity(rows)
        name = "night-" + str(day)
        if c.execute(
            "select 1 from offsets where source=? and n=?", (name, ident)
        ).fetchone():
            continue
        with c:
            for doc in motion(rows):
                key = " ".join(doc["sources"])
                if not c.execute(
                    "select 1 from findings where kind='track' and k=?", (key,)
                ).fetchone():
                    count(c, "tracks")
                    doc["positions"] = [
                        c.execute("select * from positions where id=?", (k,)).fetchone()
                        for k in doc["sources"]
                    ]
                    save(c, "track", key, ident, 1 - doc["residual"], doc)
            c.execute("insert or replace into offsets values(?,?)", (name, ident))


def step(c, index, name):
    # A rotating stream may still be committing after the reader's timeout.
    # The offset and any findings commit atomically. Retry this source on the
    # next pass and let the other three sources make progress in the meantime.
    try:
        return consume_next(c, index, name)
    except sqlite3.OperationalError as exc:
        if getattr(exc, "sqlite_errorcode", 0) & 255 != sqlite3.SQLITE_BUSY:
            raise
        print(f"{name} database busy, deferring batch", flush=True)
        return None


def consume_next(c, index, name):
    isalert = name in ("ztf", "rubin")
    row = c.execute("select n from offsets where source=?", (name,)).fetchone()
    last = row[0] if row else 0
    if not store.path(name).is_file():
        return False
    with closing(store.read(store.path(name))) as src:
        if isalert:
            rows = src.execute(
                """select rowid,k,digest,ra,dec,unixepoch(observed),raw from packets
                              where rowid>? order by rowid limit ?""",
                (last, 32 if name == "rubin" else 128),
            ).fetchall()
        else:
            rows = []
            for serial, k, h, origin in src.execute(
                "select rowid,k,digest,origin from curves where rowid>? order by rowid limit 64",
                (last,),
            ):
                last = serial
                if name == "kepler" and (
                    int(fb.identity(["independent", k])[:8], 16) % 8 < 3
                    or index.execute(
                        "select 1 from sealed_test where kic=?", (k,)
                    ).fetchone()
                ):
                    continue
                item = src.execute(
                    "select data from curves where rowid=? and digest=?", (serial, h)
                ).fetchone()
                if item:
                    rows = [(serial, k, h, origin, item[0])]
                    break
    if isalert and not rows:
        return False
    if isalert:
        cat = catalog(int(time.time() / 3600))
        with c:
            for item in rows:
                alert(c, index, name, item, cat)
            last = rows[-1][0]
            c.execute("insert or replace into offsets values(?,?)", (name, last))
    else:
        if rows:
            serial, k, h, origin, data = rows[0]
            raw = checked(data, h)
            try:
                rec = curve(index, name, k, raw, origin)
            except (ValueError, IndexError, KeyError) as error:
                rec = dict(skip=type(error).__name__, reason=str(error)[:150])
        with c:
            if rows:
                evs = rec.get("events", [])
                if not rec.get("skip"):
                    count(c, "curves")
                    count(c, "events", len(evs))
                    c.execute("delete from epochs where kind=? and k=?", (name, k))
                    c.executemany(
                        "insert into epochs values(?,?,?,?,?)",
                        [
                            (name, k, v["day"], int(np.sign(v["contrast"])), v["width"])
                            for v in evs
                        ],
                    )
                    if name == "k2":
                        count(c, "k2")
                    if rec.get("aliases"):
                        count(c, "aliases")
                else:
                    count(c, "skipped")
                save(c, name, k, h, max([abs(e["contrast"]) for e in evs] or [0]), rec)
            c.execute("insert or replace into offsets values(?,?)", (name, last))
    return bool(rows)


def manage(c):
    if store.used(c) > store.LIMITS["context"] * 0.8:
        with c:
            for table, order in (
                ("positions", "t"),
                ("objects", "observed"),
                ("findings", "stamp"),
            ):
                c.execute(
                    f"delete from {table} where rowid in (select rowid from {table} order by {order} limit (select count(*)/5 from {table}))"
                )
            c.execute(
                "delete from epochs where not exists (select 1 from findings f where f.kind=epochs.kind and f.k=epochs.k)"
            )


def run():
    guard = store.lock("context")
    c = store.database("context")
    init(c)
    index = store.read(store.DB)
    last = 0
    while guard:
        state = "Waiting for arrivals"
        if not store.writable():
            state = "Storage pause"
        else:
            manage(c)
            work = [step(c, index, k) for k in ("ztf", "rubin")]
            if time.monotonic() - last > 120:
                tracklets(c)
                last = time.monotonic()
            temp, load = map(
                float,
                subprocess.check_output(
                    [
                        "nvidia-smi",
                        "--id=0",
                        "--query-gpu=temperature.gpu,utilization.gpu",
                        "--format=csv,noheader,nounits",
                    ],
                    text=True,
                    timeout=8,
                )
                .splitlines()[0]
                .split(","),
            )
            if temp >= 75:
                state = "Thermal pause"
            elif load > 85:
                state = "Yielding to survey"
            else:
                work.extend(step(c, index, k) for k in ("k2", "kepler"))
                if any(work):
                    state = "Processing"
        totals = dict.fromkeys(
            "packets events curves k2 pairs tracks linked skipped aliases".split(), 0
        )
        totals.update(c.execute("select name,n from counts"))
        store.status("context", state, **totals, version=VERSION, promoted=False)
        time.sleep(3 if state == "Processing" else 15)


if __name__ == "__main__":
    try:
        run()
    except Exception:
        traceback.print_exc()
        store.status("context", "Stopped for integrity check", promoted=False)
        raise
