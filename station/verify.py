"""Check the original numerical report and independently repeat supported supplements."""

import hashlib
import stitched
import re
from common import *
import gpu
import follow
import screen, science
import transit


def require(test, msg):
    if not test:
        raise ValueError(msg)


def verify_source(doc):
    require(doc["versions"] == fb.versions(), "Different scientific dependencies")
    directory = DATA / "versions" / fb.identity(doc["source"])
    for name, digest in doc["source"].items():
        require(sha(directory / name) == digest, "Changed archived source " + name)


def screen_replay(c, id):
    row = c.execute("SELECT doc FROM screens WHERE id=?", (id,)).fetchone()
    if not row:
        return False
    doc = json.loads(row[0])
    require(fb.identity(doc) == id, "Damaged screen")
    verify_source(doc)
    require(doc["fnp"] == screen.snapshot()["fnp"], "Different FrankenNumPy build")
    r = doc["result"]
    k = str(r["kic"])
    cached = screen.CACHE / (id + ".fits")
    if not stitched.available(cached):
        print("Fetching original stitched table for a discarded target")
    raw = stitched.read(cached) if stitched.available(cached) else screen.fetch(k)[0]
    require(
        hashlib.sha256(raw[: r["bytes"]]).hexdigest() == r["sha256"],
        "Different source bytes",
    )
    a, _, _, _ = screen.unpack(k, raw)
    if "program" in r:
        original = a
        a, models = science.subtract(a, r["planets"]) if r["planets"] else (a, [])
        require(models == r["removed"], "Changed transit model")
        if r["trials"]:
            fresh = science.describe(
                original, r["planets"], r["program"] in ("long", "hidden"), r
            )
            require(
                fb.identity(fresh) == fb.identity(r["profile"]),
                "Timing or sparse events changed",
            )
    if not r["trials"]:
        require(
            screen.propose(k, raw, known=r.get("planets", []))["status"] == r["status"],
            "Coverage changed",
        )
        return True
    modern = "grid" in r
    if modern:
        require(
            r["grid"] in (gpu.GRID_VERSION, gpu.LEGACY_GRID), "Unknown search version"
        )

    def scan(train, *bounds):
        if modern:
            return gpu.survey(train, *bounds, grid_version=r["grid"])[:2]
        return gpu.scan(train, *bounds)

    for name in ["primary", "masked"]:
        if name == "masked" and name not in r:
            continue
        signal = r.get(name, r)
        arr = a if name == "primary" else gpu.conditioned(a, r["primary"])
        redo = screen.evaluate(arr, signal["peaks"], polish=modern)
        require(
            all(signal[key] == value for key, value in redo.items()), "Refit mismatch"
        )
        early = arr[:, arr[4] <= transit.PARAMS["last_training_quarter"]]
        peaks, _ = scan(early)
        if r.get("grid") == gpu.GRID_VERSION:
            require(peaks == signal["peaks"], "Fixed grid peaks changed")
        require(
            abs(peaks[0] / signal["peaks"][0] - 1) < 0.00005,
            "GPU strongest peak changed",
        )
    if "extended" in r:
        ext = r["extended"]
        peaks, _ = scan(a[:, a[4] <= transit.PARAMS["last_training_quarter"]], 60, 300)
        if r.get("grid") == gpu.GRID_VERSION:
            require(peaks == ext["peaks"], "Fixed extended peaks changed")
        require(abs(peaks[0] / ext["peaks"][0] - 1) < 0.00005, "Extended peak changed")
        redo = screen.extended(a, ext["peaks"])
        if ext.get("catalogs"):
            aliases = transit.nearby(
                fb.files(ext["catalogs"]), int(k), r["ra"], r["dec"], ext["period"]
            )
            require(ext["aliases"] == aliases, "Extended catalogue changed")
            if any(x["ratio"] for x in aliases):
                redo["flags"].append("Catalogue overlap")
        require(all(ext[n] == v for n, v in redo.items()), "Extended refit changed")
        print("Verified 60–300 day search", k)
    print("Verified range, CUDA strongest peaks and exact CPU fits", k, r["status"])
    return True


def verify(key):
    if not re.fullmatch("[a-f0-9]{8,64}", key):
        raise ValueError("Use 8–64 hex characters")
    c = connect()
    ids = set(
        row[0]
        for row in c.execute("SELECT id FROM screens WHERE id GLOB ?", (key + "*",))
    )
    ids.update(p.stem for p in RUNS.glob(key + "*.json"))
    paths = [
        p
        for category in ("references", "watch", "tiles")
        for p in (DATA / category).glob(key + "*.json")
        if len(p.stem) == 64
    ]
    require(len(ids) + len(paths) == 1, "Run missing or ambiguous")
    if paths:
        if paths[0].parent.name == "tiles":
            import tiles

            return tiles.verify(c, paths[0].stem)
        if paths[0].parent.name == "references":
            import reference

            return reference.check(paths[0].stem)
        import monitor

        return monitor.verify(paths[0].stem)
    id = ids.pop()
    if screen_replay(c, id):
        return
    path = fb.resolve(id)
    doc = fb.read(path)
    fb.replay(path)
    if "screen" in doc["params"]:
        require(screen_replay(c, doc["params"]["screen"]), "Missing screen")
    for row in c.execute("SELECT kind,digest FROM checks WHERE id=?", (id,)):
        kind = row["kind"]
        rec = fb.read(DATA / (row["digest"] + ".json"))
        require(rec["run"] == id and rec["kind"] == kind, "Mismatched check")
        verify_source(rec)
        options = rec["inputs"]
        paths = evidence_files({k: v for k, v in options.items() if k != "gpu"})
        expected = rec["result"]
        if kind == "gpu":
            data = gpu.load_data(doc)
            if expected.get("planets"):
                data, _ = science.subtract(data, expected["planets"])
            if "mask" in expected:
                data = gpu.conditioned(data, expected["mask"])
            result = gpu.refine(data, expected["peaks"])
            require(
                all(expected[k] == v for k, v in result.items()),
                "GPU proposal refit changed",
            )
            peaks, _ = gpu.scan(
                data[:, data[4] <= transit.PARAMS["last_training_quarter"]]
            )
            require(
                abs(peaks[0] / expected["peaks"][0] - 1) < 0.00005, "GPU peak mismatch"
            )
            print("Verified GPU strongest period and CPU refits")
            continue
        if kind == "orbits":
            result = follow.orbit_analysis(doc, expected["links"], paths)
        elif kind.startswith("tess") and not "cut" in paths:
            require(
                not json.loads(paths["sectors"].read_bytes())["results"],
                "TESS sector mismatch",
            )
            continue
        else:
            result = follow.compute(doc, kind, paths, options)
        require(fb.identity(result) == fb.identity(expected), f"{kind} result changed")
        print("Verified", kind)
    print("Evidence verified", id)


if __name__ == "__main__":
    verify(sys.argv[1])
