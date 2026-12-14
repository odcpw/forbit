"""Run python replay_field.py inside an extracted private field kit with the station science dependencies."""

import hashlib
import json
from pathlib import Path

import wavelengths as wave


def replay():
    root = Path(__file__).parent
    field = json.loads((root / "field.json").read_text())
    files = {}
    for receipt in field["receipts"]:
        h = receipt["sha256"]
        raw = (root / "responses" / h).read_bytes()
        if hashlib.sha256(raw).hexdigest() != h:
            raise ValueError("Altered response " + h)
        files[receipt["url"]] = raw

    def fetch(url, limit=4000000):
        if url not in files and hasattr(wave, "PIC") and url.startswith(wave.DESI):
            url = url.replace(wave.DESI, wave.PIC)
        raw = files[url]
        if len(raw) > limit:
            raise ValueError("Oversized response")
        return raw

    ra, dec = field["ra"], field["dec"]
    groups = {}
    for name, data in field["products"].items():
        if name == "target":
            # The seed position is an input, not an independent detection.
            groups[name] = data
        elif name == "DESI":
            groups[name] = wave.desi(field["tag"], fetch)
        elif name == "NEOWISE":
            groups[name] = wave.neowise(ra, dec, fetch)
        elif name.startswith("SPHEREx "):
            groups[name] = wave.spherex(
                ra, dec, data["release"], data["query_um"], fetch
            )
            groups[name]["query_um"] = data["query_um"]
        else:
            opts = {"footprint": data["radius"]} if name == "Gaia DR3" else {}
            if "mirror" in data:
                opts["mirror"] = data["mirror"]
            groups[name] = wave.catalogue(name, ra, dec, fetch, **opts)
            if "mirror" in data:
                groups[name]["mirror"] = data["mirror"]
        if groups[name] != data:
            raise ValueError("Different measurements for " + name)
    if wave.associations(groups) != field["pairs"]:
        raise ValueError("Different matches or displaced controls")
    print(
        "Reproduced field",
        field["id"],
        "from",
        len(field["receipts"]),
        "checked responses",
    )


if __name__ == "__main__":
    replay()
