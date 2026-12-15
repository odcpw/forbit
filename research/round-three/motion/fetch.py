"""Acquisition only. No scoring, object selection or identity display."""

import hashlib, json, os, subprocess, time
from pathlib import Path
from datetime import date

ROOT = Path(__file__).resolve().parent
CACHE = Path(
    os.environ.get("MOTION3_CACHE", Path.home() / ".cache/forbit-round3-motion")
)
FITS = Path(
    os.environ.get("MOTION2_CACHE", Path.home() / ".cache/forbit-round2-motion")
)
# SkyBoT fields near the ecliptic. Observer code I41. A and T mean anchor and target.
FIELDS = [
    ("dev", 171.26, 4.04, "2021-03-05"),
    ("F1", 48.5, 18.0, "2023-11-22"),
    ("F2", 119.0, 20.8, "2022-01-06"),
    ("F3", 194.0, -5.97, "2024-04-18"),
    ("F4", 227.0, -17.5, "2021-04-24"),
    ("F5", 2.5, 1.0, "2022-10-12"),
]


def target(day):
    return 2451544.85 + (date.fromisoformat(day) - date(2000, 1, 1)).days


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def records():
    for name, a, d, day in FIELDS:
        for shift in (0, 3):
            jd = target(day) + shift
            url = (
                f"https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-ep={jd:.8f}"
                f"&-ra={a - 0.2 * shift}&-dec={d}&-rd=1.2&-observer=I41&-mime=text&-output=basic&-filter=0&-from=fOrbit"
            )
            yield CACHE / (name + str(shift) + ".txt"), url
    for name, r in json.loads((ROOT / "images.json").read_bytes()).items():
        yield FITS / name, r["url"]


def fetch():
    for p, url in records():
        if p.exists():
            continue
        p.parent.mkdir(exist_ok=True, parents=True)
        tmp = p.with_suffix(".partial")
        time.sleep(3)
        result = subprocess.run(
            [
                "curl",
                "--max-time",
                "65",
                "--max-filesize",
                "20000000",
                "-fsSL",
                url,
                "-o",
                str(tmp),
            ]
        )
        if result.returncode or not tmp.read_bytes().startswith(
            b"# Flag: 1" if p.suffix == ".txt" else b"SIMPLE"
        ):
            print("retrieval unavailable", p.name, flush=True)
            continue
        tmp.replace(p)
        print("stored", p.name, flush=True)
    for p, url in records():
        if not p.is_file():
            raise FileNotFoundError(p)


if __name__ == "__main__":
    fetch()
