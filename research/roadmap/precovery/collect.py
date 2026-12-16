"""Build the private Study C feasibility sample. Fetch names and measurements only."""

import argparse
import hashlib
import json
import time
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

LIST = "https://ssd-api.jpl.nasa.gov/sbdb_query.api?fields=pdes&sb-class=TNO&sb-ns=n"
OBS = "https://data.minorplanetcenter.net/api/get-obs"
COUNT = 160
LIMIT = 8 * 2**20


def digest(data):
    return hashlib.sha256(data).hexdigest()


def save(path, data):
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"refusing to replace {path.name}")
    else:
        with path.open("xb") as stream:
            stream.write(data)


def roster(path):
    response = json.loads(path.read_bytes())
    names = [r[0] for r in response["data"]]
    if (
        response["fields"] != ["pdes"]
        or len(set(names)) != int(response["count"])
        or len(names) != len(set(names))
        or not all(n.isdecimal() for n in names)
    ):
        raise ValueError("unexpected JPL format")
    names.remove("15760")  # API format example excluded before sampling
    return sorted(names, key=lambda n: digest(f"C-06-09-v1/{n}".encode()))[:COUNT]


def fetch(root):
    if root.resolve().is_relative_to(Path(__file__).resolve().parents[3]):
        raise ValueError("private root outside Git required")
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    ids = root / "tno.json"
    if not ids.exists():
        with urlopen(LIST, timeout=30) as response:
            save(ids, response.read(LIMIT))
    manifest = roster(ids)
    save(root / "roster.json", json.dumps(manifest).encode())
    for i, name in enumerate(manifest):
        path = root / f"mpc-{name}.json"
        if path.exists():
            continue
        request = Request(
            OBS,
            method="GET",
            data=json.dumps({"desigs": [name], "output_format": ["ADES_DF"]}).encode(),
            headers={"Content-Type": "application/json"},
        )
        time.sleep(1)
        try:
            with urlopen(request, timeout=30) as response:
                body = response.read(LIMIT + 1)
            if len(body) > LIMIT:
                print(i, "oversize", flush=True)
                continue
            rows = json.loads(body)[0]["ADES_DF"]
            if (
                not isinstance(rows, list)
                or not rows
                or any(str(r["permid"]) != name for r in rows)
            ):
                print(i, "missing or ambiguous", flush=True)
                continue
            save(path, body)
            print(i, "cached", flush=True)
        except HTTPError as exc:
            print(i, "HTTP", exc.code, flush=True)
            if exc.code in (403, 429, 503):
                raise
        except (OSError, ValueError, IndexError, KeyError, TypeError) as exc:
            print(i, type(exc).__name__, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("private", type=Path)
    fetch(parser.parse_args().private)
