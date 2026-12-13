"""Bounded follow-up work. Cache by inputs and implementation, never reclassify a detection."""

from functools import lru_cache
import time
import traceback

from common import DATA, HERE, connect, fb, sha, utc, write_json

FOLDER = DATA / "investigations"
FILES = ("run.py", "requirements.txt", "controls.json", "README.md", "LICENSE")
FOCUS = ("8805426", "6271633")


@lru_cache
def version(lane):
    names = {
        "Kepler": [
            "models.py",
            "morphology.py",
            "shortlist.py",
            "vetting.py",
            "../engine/transit.py",
        ],
        "Infrared": ["infrared.py", "anomalies.py"],
        "benchmark": [
            "benchmark/run.py",
            "benchmark/controls.json",
            "screen.py",
            "gpu.py",
            "fold.cu",
            "follow.py",
            "science.py",
            "../engine/transit.py",
        ],
    }[lane]
    return {
        name: sha(HERE / name) for name in names + ["investigate.py", "science.lock"]
    }


def key(lane, inputs):
    return fb.identity(dict(lane=lane, inputs=inputs, software=version(lane)))


def lookup(lane, inputs):
    k = key(lane, inputs)
    path = FOLDER / k
    if not path.is_file():
        return
    digest = path.read_text().strip()
    if len(digest) != 64 or not all(v in "0123456789abcdef" for v in digest):
        raise ValueError("Invalid job")
    doc = fb.read(FOLDER / (digest + ".json"))
    if doc["key"] != k or doc["software"] != version(lane):
        raise ValueError("Wrong job")
    return dict(doc, digest=digest)


def save(lane, inputs, result, refs):
    from common import atomic_write

    k = key(lane, inputs)
    doc = dict(
        key=k,
        software=version(lane),
        inputs=inputs,
        raw=refs,
        result=result,
        created=utc(),
        versions=fb.versions(),
    )
    digest = fb.identity(doc)
    write_json(FOLDER / (digest + ".json"), doc)
    atomic_write(FOLDER / k, digest.encode())
    print(lane, digest, flush=True)
    return dict(doc, digest=digest)


def model_inputs(run, target, gaia):
    return dict(run=run, target=target, gaia=gaia)


def kepler(c):
    import models, shortlist, lab

    targets = sorted(shortlist.targets(c), key=lambda t: t["kic"] not in FOCUS)
    for target in targets:
        k = target["kic"]
        gaia = shortlist.lookup(c, target).get("Gaia", {}).get("value")
        if not gaia:
            continue
        run = c.execute(
            "select id from statistics where kic=? order by stamp desc limit 1", (k,)
        ).fetchone()[0]
        inputs = model_inputs(run, target, gaia)
        if lookup("Kepler", inputs):
            continue
        refs = []
        try:
            print("Fitting", k, flush=True)
            result = models.analyze(run, target, gaia, lab, refs)
            save("Kepler", inputs, result, refs)
        except Exception:
            traceback.print_exc()
        yield


def images(c):
    import infrared, lab, lab_review

    for target, digest in c.execute(
        "select target,digest from lab_result where lane='Infrared' and (state='review' or summary='W3 image reviewed') order by stamp"
    ).fetchall():
        try:
            doc = lab_review.packet(c, digest)
            e = doc["evidence"]
            row = e["row"]
            record = lookup("Infrared", row)
            if not record:
                refs = []
                record = save("Infrared", row, infrared.analyze(row, lab, refs), refs)
            if record == e.get("imaging"):
                continue
            e["imaging"] = record
            e["blockers"] = record["result"]["holds"]
            with c:
                c.execute("begin immediate")
                lab_review.packet(c, digest)
                lab_review.save(
                    c,
                    "Infrared",
                    target,
                    "incomplete" if e["blockers"] else "review",
                    "W3 image reviewed",
                    e,
                    doc["inputs"],
                )
        except Exception:
            traceback.print_exc()
        yield


def station_detector(a):
    import screen, gpu

    peaks, _, _ = gpu.survey(a[:, a[4] <= 11])
    r = screen.evaluate(a, peaks, polish=True)
    return {
        k: r[k] for k in ("period", "hours", "epoch", "training", "holdout", "flags")
    }


def benchmark():
    from benchmark import run

    cache = DATA / "kepler-cache"
    if lookup("benchmark", {}):
        return
    print("Running recovery benchmark", flush=True)
    station = run.evaluate(cache, detector=station_detector)
    baseline = run.evaluate(cache, offline=True)
    save("benchmark", {}, dict(gpu=station, baseline=baseline), [])


def main():
    import fcntl
    from contextlib import closing

    FOLDER.mkdir(mode=0o700, exist_ok=True)
    lock = (FOLDER / "worker.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    with closing(connect()) as c:
        while True:
            for task in (images, kepler):
                try:
                    for i, _ in enumerate(task(c)):
                        if i >= 7:
                            break
                except Exception:
                    traceback.print_exc()
            try:
                benchmark()
            except Exception:
                traceback.print_exc()
            time.sleep(300)


if __name__ == "__main__":
    main()
