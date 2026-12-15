"""Private observatory. Only the same-origin focus action changes scheduling."""

import fresh
import figure
import lab_review
import observatory
import metrics
import triples
import reserve
import console_view
import mimetypes
import re
import shutil
import threading
from functools import lru_cache
from collections import deque
import subprocess

telemetry = deque(maxlen=20)


def sample():
    while True:
        try:
            text = subprocess.check_output(
                [
                    "nvidia-smi",
                    "--query-gpu=utilization.gpu,power.draw,temperature.gpu",
                    "--format=csv,nounits,noheader",
                ],
                timeout=6,
                text=True,
            )
            telemetry.append((time.time(),*map(float, text.splitlines()[0].split(","))))
        except (OSError, ValueError, subprocess.SubprocessError):
            telemetry.clear()
        time.sleep(3)


from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse, parse_qs
from datetime import datetime
from contextlib import closing
from common import DATA, DB, HERE, ROOT, fb, json, sqlite3, time, utc, write_json, sha

PUBLIC = HERE.parent / "web/dist"
LANES = ["kepler", "ztf", "gpu", "confirm", "vet", "orbits", "watch"]
if not DB.exists():
    raise RuntimeError("Run worker.py sync first")


def readfile(name):
    p = DATA / (name + ".json")
    return json.loads(p.read_bytes()) if p.is_file() else {}


def research_summary(c):
    pairs = readfile("coincidence")
    if pairs:
        pairs["matches"] = [
            m for m in pairs["matches"] if m["a"]["review"] or m["b"]["review"]
        ]
    rechecks = readfile("rechecks/latest")
    for report in rechecks.get("reports", {}).values():
        report["current"] = bool(
            c.execute(
                "select 1 from lab_result where target=? and digest=?",
                (report["target"], report["parent"]),
            ).fetchone()
        )
    return dict(
        pairs=pairs or None,
        rechecks=rechecks or None,
        trial=readfile("blind-noise-v1/status") or None,
        noise=readfile("balanced-v2/noise/status") or None,
        pulses=readfile("balanced-v2/pulses/status") or None,
        bright=readfile("brightening/status") or None,
    )


def timing_summary():
    pointer = readfile("timing-trial/status")
    if not pointer:
        return None
    digest = pointer["digest"]
    if not re.fullmatch("[a-f0-9]{64}", digest):
        raise ValueError("Invalid trial identifier")
    trial = fb.read(DATA / "timing-trial" / (digest + ".json"))
    if trial["protocol"]["panel"] != pointer["panel"]:
        raise ValueError("Wrong timing panel")
    out = dict(pointer, hosts=trial["hosts"], pairs=trial["pairs"], ppm=trial["protocol"]["ppm"])
    done = readfile("blind-timing/status")
    if done:
        key = done["digest"]
        if not re.fullmatch("[a-f0-9]{64}", key):
            raise ValueError("Invalid holdout identifier")
        report = fb.read(DATA / "blind-timing" / (key + ".json"))
        if report["protocol"]["development_digest"] == digest:
            out["blind"] = dict(report["result"], digest=key, stamp=done["stamp"])
            replay = readfile("timing-trial/replay")
            if replay.get("seal") == key:
                out["download"] = replay["sha256"]
                out["ranking"] = replay["ranking"]
                methods = readfile("methods/report")
                if methods.get("kit") == replay["sha256"]:
                    out["methods"] = methods
    return out


def report(id):
    if not re.fullmatch("[a-f0-9]{64}", id):
        raise ValueError("invalid id")
    return fb.read(DATA / (id + ".json"))


def detail(c, id):
    row = c.execute("SELECT doc FROM screens WHERE id=?", (id,)).fetchone()
    if row:
        d = json.loads(row[0])
        if fb.identity(d) != id:
            raise ValueError("Changed screen")
        return dict(id=id, checks={}, **d)
    id = fb.resolve(id).stem
    r = fb.read(fb.resolve(id))
    extra = {}
    for row in c.execute("SELECT kind,digest FROM checks WHERE id=?", (id,)):
        extra[row["kind"]] = dict(digest=row["digest"], **report(row["digest"]))
    if "gpu" in extra:
        extra["gpu"]["on_board"] = bool(
            c.execute("SELECT 1 FROM alternates WHERE id=?", (id,)).fetchone()
        )
    if "screen" in r["params"]:
        fast = detail(c, r["params"]["screen"])
        extra["screen"] = {"result": fast["result"], "digest": fast["id"]}
    return dict(id=id, checks=extra, **r)


@lru_cache(1)
def services(window):
    names = [
        "buffer",
        "survey",
        "stack",
        "calibrate",
        "evidence",
        "alerts",
        "tica",
        "tiles",
        "lab",
        "investigate",
        "resample",
        "nullsearch",
        "brighten",
        "coincidence",
        "panel",
        "explore",
        "reservoir",
        "stream@ztf",
        "stream@rubin",
        "k2",
        "comparison",
        "context",
        "wavelengths",
        "colours",
    ]
    try:
        reply = subprocess.run(
            ["systemctl", "--user", "is-active", *["forbit-" + name for name in names]],
            timeout=3,
            capture_output=True,
            text=True,
        )
        states = reply.stdout.splitlines()
    except (OSError, subprocess.TimeoutExpired):
        states = []
    return {
        n: dict(live=v == "active", state=v.title(), retries=0, target="")
        for n, v in zip(
            names, states if len(states) == len(names) else ["unknown"] * len(names)
        )
    }


def state(c):
    lanes = {}
    for name in LANES:
        d = readfile(name)
        d["live"] = bool(
            d and time.time() - datetime.fromisoformat(d["utc"]).timestamp() < 35
        )
        d["retries"] = c.execute(
            "SELECT COUNT(*) FROM jobs WHERE lane=? AND finished IS NULL AND attempts>0",
            (name,),
        ).fetchone()[0]
        if name == "watch":
            d["retries"] = c.execute(
                "select count(*) from watchlist where error is not null"
            ).fetchone()[0]
        lanes[name] = d
    extra = services(int(time.time() / 15))
    for name, item in extra.items():
        lanes[name] = dict(item)
    lanes["buffer"]["target"] = readfile("prefetch").get("state", "")
    if (
        c.execute(
            "select 1 from surveys where unixepoch(stamp)>unixepoch()-9*86400"
        ).fetchone()
        is None
    ):
        lanes["survey"].update(state="Stale catalogue", live=False)
    stats = dict(
        c.execute("""SELECT count(distinct case when period is not null then name end) stars,
    sum(source='kepler' and period is null) skipped, sum(source='ztf') fields,
    sum(tracks) tracks,sum(review) pending FROM records""").fetchone()
    )
    stats.update(
        dict(
            c.execute("""SELECT count(*) scans, sum(json_extract(summary,'$.trials')) trials,
    (select count(*) from alternates) leads FROM checks WHERE kind='gpu'""").fetchone()
        )
    )
    fast = dict(
        c.execute("""SELECT count(*) processed,coalesce(sum(trials),0) trials,coalesce(sum(trials>0),0) scans,coalesce(sum(promoted),0) promoted,
         coalesce(sum(audit),0) audits,coalesce(sum(seconds),0) seconds,min(stamp) started FROM screens""").fetchone()
    )
    stats["pending"] = (
        c.execute("""SELECT count(*) FROM records r WHERE review=1 AND NOT EXISTS
        (SELECT 1 FROM alternates t WHERE t.id=r.id)""").fetchone()[0]
    )
    stats["scans"] += fast["scans"]
    stats["trials"] += fast["trials"]
    stats["first"] = fast
    monitor = [m for m in list(telemetry) if time.time()-m[0]<65]
    if monitor:
        stats["load"] = round(sum(v[1] for v in monitor) / len(monitor))
        stats["watts"] = round(sum(v[2] for v in monitor) / len(monitor))
        stats["temperature"] = round(monitor[-1][3])
    stats["calibration"] = dict(
        c.execute("""SELECT count(*) tests,coalesce(sum(iteration>0),0) injected,
        coalesce(sum(json_extract(doc,'$.recovered')),0) recovered,
        coalesce(sum(json_extract(doc,'$.passed')),0) inverted_passed,
        coalesce(sum(trials),0) trials FROM controls""").fetchone()
    )
    fast["last_hour"] = c.execute(
        "SELECT count(*) FROM screens WHERE trials>0 AND stamp>=?",
        (utc(time.time() - 3600),),
    ).fetchone()[0]
    fast["last_minute"] = c.execute(
        "SELECT count(*) FROM screens WHERE trials>0 AND stamp>=?",
        (utc(time.time() - 60),),
    ).fetchone()[0]
    controls = []
    for prefix in ["5945c3cace3c", "60ea4abf0b9e", "0a0b72d624c9", "affead306300"]:
        row = c.execute(
            "SELECT * FROM records WHERE id GLOB ?", (prefix + "*",)
        ).fetchone()
        if row:
            controls.append(dict(row))
    curves = []
    for row in controls[:2]:
        r = fb.read(fb.resolve(row["id"]))["result"]
        if row["source"] == "kepler":
            curves.append(
                dict(data=r["late_plot"], events=r["holdout"]["n"], period=r["period"])
            )
        else:
            t = r["tracks"][0]
            curves.append(
                dict(
                    data=t["observations"][0]["stamp"][10],
                    speed=(t["east"] ** 2 + t["north"] ** 2) ** 0.5,
                    frames=len(r["frames"]),
                )
            )
    return dict(
        notice=c.execute("select coalesce(max(stamp),'') from news").fetchone()[0],
        lanes=lanes,
        stats=stats,
        utc=utc(),
        controls=controls,
        curves=curves,
        catalog=readfile("catalog"),
        free=round(shutil.disk_usage(ROOT).free / 2**30, 1),
    )


def records(c, q):
    cond = ["1"]
    args = []
    if q.get("source") in ("kepler", "ztf"):
        cond.append("source=?")
        args.append(q["source"])
    if q.get("review") == "1":
        cond.append("(review=1 OR lead=1)")
    if term := q.get("q", "")[:90].strip():
        cond.append("(name LIKE ? OR records.id LIKE ? OR names LIKE ?)")
        args += ["%" + term + "%"] * 3
    stmt = """SELECT records.*,alt.id IS NOT NULL AS lead FROM records
        LEFT JOIN alternates alt ON alt.id=records.id WHERE """ + " AND ".join(cond)
    limit = max(1, min(100, int(q.get("limit", 25))))
    offset = max(0, int(q.get("offset", 0)))
    rows = c.execute(
        stmt + " ORDER BY stamp DESC LIMIT ? OFFSET ?", [*args, limit + 1, offset]
    ).fetchall()
    return dict(rows=[dict(x) for x in rows[:limit]], more=len(rows) > limit)


@lru_cache(64)
def field(id):
    doc = fb.read(fb.resolve(id))
    path = DATA / ("field-" + id + ".json")
    if not path.exists():
        import motion

        points = motion.detections(
            fb.files({"image": doc["inputs"]["image0"]})["image"], doc["params"]
        )["points"]
        write_json(path, points[:, [2, 3, 6]].round(7).tolist())
    return dict(
        id=id,
        stars=json.loads(path.read_bytes()),
        tracks=[
            dict(
                name=t["matches"][0]["name"] if t["matches"] else f"Track {i + 1}",
                path=[[a["ra"], a["dec"], a["utc"]] for a in t["observations"]],
            )
            for i, t in enumerate(doc["result"]["tracks"])
        ],
    )


@lru_cache(1)
def catalog():
    import numpy as np
    from astropy.io import fits

    with fits.open(ROOT / "selection/source.fits") as h:
        return [
            np.asarray(h[1].data[n], dtype=float)
            for n in ("ra", "dec", "phot_g_mean_mag", "kic")
        ]


@lru_cache(128)
def neighbors(ra, dec):
    import numpy as np

    x, y, g, k = catalog()
    dist = np.hypot((x - ra) * np.cos(np.deg2rad(dec)), y - dec)
    select = np.flatnonzero((dist < 0.15) & np.isfinite(g) & (dist > 0.00005))
    return [
        [float(x[j]), float(y[j]), round(float(g[j]), 2), int(k[j])]
        for j in select[np.argsort(dist[select])[:600]]
    ]


def sky(c, q):
    points = [
        dict(r)
        for r in c.execute(
            "SELECT id,name,ra,dec,status,review,source,tracks,period FROM records ORDER BY stamp DESC LIMIT 20000"
        )
    ]
    id = q.get("id", "")
    if id and not any(p["id"] == id for p in points):
        row = c.execute("SELECT * FROM records WHERE id=?", (id,)).fetchone()
        if row:
            points.insert(0, dict(row))
        elif id.startswith("kic-"):
            star = observatory.find(c, id[4:])
            points.insert(
                0,
                dict(
                    id=id,
                    ra=star["ra"],
                    dec=star["dec"],
                    source="kepler",
                    name="KIC " + star["kic"],
                    status="Catalogue",
                    pending=True,
                ),
            )
    for key in ("0a0b72d624c9", "60ea4abf0b9e"):
        if not any(p["id"].startswith(key) for p in points):
            row = c.execute(
                "SELECT * FROM records WHERE id GLOB ?", (key + "*",)
            ).fetchone()
            if row:
                points.append(dict(row))
    return dict(
        points=points,
        nearby=next(
            (
                neighbors(p["ra"], p["dec"])
                for p in points
                if p["id"] == id and p["source"] == "kepler"
            ),
            [],
        ),
        field=field(id)
        if id and any(p["id"] == id and p["source"] == "ztf" for p in points)
        else None,
    )


class Handler(BaseHTTPRequestHandler):
    def do_POST(self):
        host = self.headers.get("Host", "")
        if not (
            self.path == "/api/focus"
            and host
            in ("100.81.187.69:8147", "3090:8147", "3090.bumblebee-hue.ts.net:8147")
            and self.headers.get("Origin") == "http://" + host
            and self.headers.get("Content-Type") == "application/json"
        ):
            return self.send_error(403)
        try:
            size = int(self.headers.get("Content-Length", "0"))
            if not 0 < size <= 64:
                raise ValueError("size")
            body = json.loads(self.rfile.read(size))
            with closing(sqlite3.connect(DB, timeout=5)) as c:
                c.row_factory = sqlite3.Row
                response = json.dumps(observatory.focus(c, str(body["kic"]))).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(response)))
            self.end_headers()
            self.wfile.write(response)
        except (ValueError, TypeError, KeyError):
            self.send_error(400)

    def do_GET(self):
        try:
            url = urlparse(self.path)
            path = url.path
            if path.startswith("/api/"):
                if self.headers.get("Host", "").split(":")[0] not in (
                    "100.81.187.69",
                    "3090",
                    "3090.bumblebee-hue.ts.net",
                ):
                    return self.send_error(403)
                q = {k: v[0] for k, v in parse_qs(url.query).items()}
                with closing(
                    sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=5)
                ) as c:
                    c.row_factory = sqlite3.Row
                    if path == "/api/observatory":
                        out = observatory.overview(c)
                        source = readfile("prefetch")
                        if source:
                            items = reserve.inventory()
                            now = time.time()
                            online = (
                                now - datetime.fromisoformat(source["utc"]).timestamp()
                                < 35
                            )
                            phase = source["state"] if online else "Downloader offline"
                            size = sum(i.size for i in items)
                            if reserve.releasing(items, source, now):
                                phase = (
                                    "Using reserve" if online else "Downloader offline"
                                )
                            elif phase == "Downloading":
                                phase = "Filling" if reserve.filling(size) else "Ready"
                            out["buffer"] = dict(
                                state=phase,
                                files=len(items),
                                bytes=size,
                                capacity=reserve.CAPACITY,
                                target=reserve.TARGET,
                                active=source["active"] if online else 0,
                                updated=source["utc"],
                            )
                    elif path == "/api/benchmark":
                        out = lab_review.benchmark_kit()
                    elif path == "/api/recovery-kit":
                        bundle = DATA / "timing-trial" / "replay.zip"
                        digest = (timing_summary() or {}).get("download")
                        if not digest or not bundle.is_file() or sha(bundle) != digest:
                            return self.send_error(404)
                        out = bundle.read_bytes()
                    elif path == "/api/methods-kit":
                        bundle = DATA / "methods/report.zip"
                        receipt = (timing_summary() or {}).get("methods")
                        if not receipt or not bundle.is_file() or sha(bundle) != receipt["sha256"]:
                            return self.send_error(404)
                        out = bundle.read_bytes()
                    elif path == "/api/lab":
                        out = lab_review.summary(c)
                        out["sweep"] = readfile("sky/latest") or None
                        out["research"] = research_summary(c)
                    elif path == "/api/figure":
                        lab_review.packet(c, q["id"])
                        out = figure.png(q["id"])
                    elif path == "/api/review":
                        out = lab_review.packet(c, q["id"])
                    elif path == "/api/triple":
                        doc = lab_review.packet(c, q["id"])
                        out = triples.supplement(q["id"], doc) or {}
                    elif path == "/api/volunteer":
                        out = lab_review.kit(c, q["id"])
                    elif path == "/api/fresh":
                        out = fresh.recent(c)
                    elif path == "/api/study":
                        import study_replay
                        out = study_replay.package()
                    elif path == "/api/exploratory":
                        from research_view import findings
                        out = findings()
                    elif path == "/api/secondary":
                        from secondary_view import summary
                        out = summary(c, q.get("kic"))
                    elif path == "/api/wavelengths":
                        from archive_view import recent
                        out = recent()
                    elif path == "/api/colours":
                        from colour_view import lookup, summary
                        out = lookup(q["key"]) if "key" in q else summary()
                    elif path == "/api/colour-kit":
                        from colour_view import package, methods
                        if q.get("study") == "methods":
                            out = methods()
                        elif q.get("study") == "closed":
                            out = package()
                        else:
                            out = package(int(q["field"]), int(q["row"]))
                    elif path == "/api/wavelength-kit":
                        from archive_view import package
                        number = int(q["field"])
                        if not 1 <= number <= 1_000_000_000:
                            return self.send_error(404)
                        out = package(number)
                    elif path == "/api/closed-comparison":
                        from research_kit import comparison
                        out = comparison()
                    elif path == "/api/closed-batch":
                        from cycle_replay import package
                        number = int(q["number"])
                        if not 1 <= number <= 1_000_000:
                            return self.send_error(404)
                        out = package(number)
                    elif path == "/api/tile":
                        out = fresh.report(c, q["id"])
                    elif path == "/api/survey":
                        out = dict(metrics.summary(), null_search=readfile("null-search/status") or None,
                                   calibration=readfile("lab/calibration"), timing=timing_summary())
                    elif path == "/api/panel-misses":
                        digest = readfile("lab/calibration").get("misses", "")
                        if not re.fullmatch("[a-f0-9]{64}", digest):
                            return self.send_error(404)
                        out = fb.read(DATA / "lab" / (digest + ".json"))
                    elif path == "/api/partial":
                        if not c.execute(
                            "select 1 from partial_stacks where digest=?", (q["id"],)
                        ).fetchone():
                            return self.send_error(404)
                        out = report(q["id"])
                    elif path == "/api/challenge":
                        out = report(readfile("nasa-challenge")["digest"])
                    elif path == "/api/atlas":
                        out = metrics.static(metrics.current(c)["version"])
                    elif path == "/api/marks":
                        out = metrics.marks(c)
                    elif path == "/api/plan":
                        out = report(q["id"])
                        if not c.execute(
                            "select 1 from predictions where id=?", (q["id"],)
                        ).fetchone():
                            return self.send_error(404)
                    elif path == "/api/stars":
                        out = observatory.stars(c, q)
                    elif path == "/api/star":
                        out = observatory.star(c, q["kic"])
                        out["coverage"] = metrics.info(c, out)
                        import math

                        out["nearby"] = [
                            dict(
                                kic=k,
                                mag=mag,
                                ra=a,
                                dec=b,
                                distance=round(
                                    3600
                                    * math.hypot(
                                        (a - out["ra"])
                                        * math.cos(math.radians(out["dec"])),
                                        b - out["dec"],
                                    ),
                                    2,
                                ),
                            )
                            for a, b, mag, k in neighbors(out["ra"], out["dec"])[:10]
                            if str(k) != q["kic"]
                        ]
                    elif path == "/api/watch":
                        out = observatory.visits(c, q["kic"])
                    elif path == "/api/state":
                        out = state(c)
                    elif path == "/api/flight":
                        out = console_view.overview(c)
                    elif path == "/api/kepler-field":
                        out = console_view.field()
                    elif path == "/api/log":
                        out = records(c, q)
                    elif path == "/api/sky":
                        out = sky(c, q)
                        stack = c.execute(
                            "select doc from stacks where id=?", (q.get("id", ""),)
                        ).fetchone()
                        if stack:
                            out["stack"] = json.loads(stack[0])
                    elif path == "/api/run":
                        out = detail(c, q["id"])
                    else:
                        return self.send_error(404)
                if path == "/api/colour-kit" and hasattr(out, "read"):
                    data = out
                    mime = "application/zip"
                elif isinstance(out, bytes):
                    data = out
                    mime = (
                        "image/png"
                        if path == "/api/figure"
                        else (
                            "application/zip"
                            if path in ("/api/volunteer", "/api/benchmark", "/api/recovery-kit", "/api/methods-kit", "/api/closed-batch", "/api/closed-comparison", "/api/wavelength-kit", "/api/colour-kit")
                            else "application/octet-stream"
                        )
                    )
                else:
                    data = json.dumps(
                        out, allow_nan=False, separators=(",", ":")
                    ).encode()
                    mime = "application/json"
            else:
                if path == "/":
                    path = "/index.html"
                f = (PUBLIC / path[1:]).resolve()
                if not f.is_relative_to(PUBLIC) or not f.is_file():
                    return self.send_error(404)
                data = f.read_bytes()
                mime = mimetypes.guess_type(path)[0] or "application/octet-stream"
            self.send_response(200)
            self.send_header("Content-Type", mime)
            if path == "/api/study":
                self.send_header("Content-Disposition", 'attachment; filename="forbit-study.json"')
            if path == "/api/closed-comparison":
                self.send_header("Content-Disposition", 'attachment; filename="forbit-comparison.zip"')
            if path == "/api/wavelength-kit":
                self.send_header("Content-Disposition", f'attachment; filename="forbit-field-{number}.zip"')
            if path == "/api/colour-kit":
                filename = {"methods":"colour-methods", "closed":"colour-study"}.get(q.get("study"))
                if not filename:
                    filename = f'object-{int(q["field"])}-{int(q["row"])}'
                self.send_header("Content-Disposition", f'attachment; filename="forbit-{filename}.zip"')
            if path == "/api/closed-batch":
                self.send_header("Content-Disposition", f'attachment; filename="forbit-batch-{number}.zip"')
            if path == "/api/recovery-kit":
                self.send_header("Content-Disposition", 'attachment; filename="forbit-replay.zip"')
            if path == "/api/methods-kit":
                self.send_header("Content-Disposition", 'attachment; filename="forbit-methods.zip"')
            if path == "/api/benchmark":
                self.send_header(
                    "Content-Disposition",
                    'attachment; filename="forbit-kepler-benchmark.zip"',
                )
            if path == "/api/volunteer":
                self.send_header(
                    "Content-Disposition",
                    f'attachment; filename="orbit-{q["id"][:12]}.zip"',
                )
            self.send_header(
                "Cache-Control",
                "public,max-age=86400"
                if path.startswith("/assets/") or path.endswith((".png", ".json", ".jpg")) or path == "/api/kepler-field"
                else "no-store",
            )
            if hasattr(data,"read"):
                size=data.seek(0,2)
                data.seek(0)
            else:
                size=len(data)
            self.send_header("Content-Length", str(size))
            self.send_header(
                "Content-Security-Policy",
                "default-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; frame-ancestors 'none'; base-uri 'none'",
            )
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.end_headers()
            if hasattr(data,"read"):
                with data:
                    shutil.copyfileobj(data,self.wfile)
            else:
                self.wfile.write(data)
        except (BrokenPipeError, ConnectionResetError):
            pass
        except (KeyError, ValueError, FileNotFoundError):
            self.send_error(404)

    def log_message(self, *args):
        pass


if __name__ == "__main__":
    from common import connect

    with closing(connect()) as c, c:
        lab_review.init(c)
    threading.Thread(target=sample, daemon=True).start()
    ThreadingHTTPServer(("100.81.187.69", 8147), Handler).serve_forever()
