"""Outgoing only. Publish signed, bounded observations. No input from the public site."""

from dashboard_address import BIND, PORT
import base64
import http.client
import json
import re
import subprocess
import sys
from urllib.parse import urlsplit
from common import fb
from research_view import (
    date,
    checksum,
    number,
    numbers,
    worker,
    snapshot,
    store,
    closing,
)
import time

DOMAIN = "forbit-observatory.odcpw.chatgpt.site"
PATTERNS = {
    "Kepler": (r"KIC [0-9]{5,9}", "Screened star"),
    "ZTF": (r"ZTF[0-9]{2}[a-z]{7}", "Public alert"),
    "Rubin": (r"[0-9]{8,21}", "Public alert"),
    "TESS": (r"S[0-9]{1,3} · C[1-4] CCD [1-4]", "Image strip reference"),
    "K2": (r"EPIC [0-9]{9}", "Archive replay"),
}


def get(path):
    with closing(http.client.HTTPConnection(BIND, PORT, timeout=12)) as c:
        c.request("GET", "/api/" + path)
        r = c.getresponse()
        if r.status != 200:
            raise ValueError(path)
        return json.loads(r.read())


def sample():
    x = get("state")
    f = get("flight")
    stats = x["stats"]
    first = numbers(stats["first"], "last_hour last_minute")
    points = []
    for p in f["points"]:
        key, s = p["name"], p["source"]
        if s not in PATTERNS or not re.fullmatch(PATTERNS[s][0], key):
            continue
        if s == "Kepler" and p.get("status") != "GPU rejected":
            continue
        points.append(
            dict(
                name=key,
                source=s,
                uid=s + "-" + key,
                status=PATTERNS[s][1],
                **numbers(p, "ra dec"),
                **{key: date(p.get(key)) for key in ("stamp", "received", "produced")},
            )
        )
    streams = {}
    for name in ("ztf", "rubin"):
        o = f["streams"].get(name, {})
        streams[name] = dict(
            **worker(o),
            **numbers(o, "hour prompt undated skipped gaps topics"),
            lastPacket=date(o.get("lastPacket")),
            recentObservation=date(o.get("recentObservation")),
        )
    a = f.get("analysis", {})
    flight = dict(
        **numbers(f, "storage capacity"),
        stamp=date(f["stamp"]),
        points=points,
        streams=streams,
        kepler=numbers(f["kepler"], "items"),
        k2=numbers(f["k2"], "items"),
        analysis=dict(
            **numbers(a, "batch completed"),
            processed=numbers(a.get("processed", {}), "kepler k2"),
        ),
        research=snapshot(time.time()),
        errors=[n for n in ("ztf", "rubin", "analysis") if n in f.get("errors", [])],
    )
    return dict(
        utc=flight["stamp"],
        stats=dict(
            first=first, **numbers(stats, "load watts temperature stars tracks fields")
        ),
        flight=flight,
    )


def references():
    """Two fixed recovered controls. Exclude all live review dossiers."""
    rows = []
    with closing(store.read(store.DB)) as db:
        for prefix, source in (("5945c3cace3c", "Kepler"), ("60ea4abf0b9e", "ZTF")):
            ((key,),) = db.execute(
                "select id from records where id glob ?", (prefix + "*",)
            ).fetchall()
            doc = fb.read(fb.resolve(key))
            r = doc["result"]
            inputs = []
            for label, entry in doc["inputs"].items():
                if label not in ("curve", "image0", "image1", "image2", "image3"):
                    continue
                url = entry["url"]
                parts = urlsplit(url)
                if parts.scheme != "https" or parts.netloc not in (
                    "archive.stsci.edu",
                    "irsa.ipac.caltech.edu",
                ):
                    raise ValueError("Unexpected archive")
                inputs.append(dict(url=url, digest=checksum(entry["sha256"])))
            star = source == "Kepler"
            if star:
                assert str(r["kic"]) == "11446443"
                result = dict(
                    **numbers(
                        r, "ra dec period hours odd_even_z raw_aperture_median_ppm"
                    ),
                    early=list(map(number, r["early_plot"])),
                    late=list(map(number, r["late_plot"])),
                    holdout=numbers(r["holdout"], "depth snr n"),
                    secondary=number(r["secondary"]["snr"]),
                )
            else:
                t = r["tracks"][0]
                assert t["matches"][0]["name"].startswith("85008 ")
                result = dict(
                    **numbers(t["observations"][0], "ra dec"),
                    **numbers(t, "east north"),
                    match=number(t["matches"][0]["arcsec"]),
                    frames=[
                        dict(
                            **numbers(o, "ra dec"),
                            pixels=[list(map(number, line)) for line in o["stamp"]],
                        )
                        for o in t["observations"]
                    ],
                )
            rows.append(
                dict(
                    name="TrES-2 b" if star else "Asteroid 85008",
                    source=source,
                    uid="ref-" + source,
                    status="Known planet · reference"
                    if star
                    else "Known asteroid · reference",
                    report=source,
                    digest=checksum(key),
                    inputs=inputs,
                    **result,
                )
            )
    return rows


def publish(payload):
    if len(payload) > 240000:
        raise ValueError("Oversized packet")
    sig = subprocess.run(
        ["openssl", "dgst", "-sha256", "-sign", str(store.HOME / "site-signing.pem")],
        input=payload,
        capture_output=True,
        check=True,
    ).stdout
    with closing(http.client.HTTPSConnection(DOMAIN, timeout=15)) as c:
        c.request(
            "POST",
            "/ingest",
            payload,
            {
                "Content-Type": "application/json",
                "X-Forbit-Signature": base64.b64encode(sig).decode(),
            },
        )
        result = c.getresponse()
        if result.status != 204:
            raise ValueError(f"Publication rejected ({result.status})")


if __name__ == "__main__":
    mode = sys.argv[1]
    obj = references() if mode == "references" else sample()
    raw = json.dumps(obj, allow_nan=False, separators=(",", ":")).encode()
    if mode in ("preview", "references"):
        sys.stdout.buffer.write(raw)
    elif mode == "publish":
        publish(raw)
        print(obj["utc"], len(raw), "bytes accepted")
    else:
        raise SystemExit("Choose preview, references or publish")
