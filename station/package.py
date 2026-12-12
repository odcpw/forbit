"""Package a full report, its checks, and all referenced raw inputs for local review."""

import shutil
import zipfile
from common import DATA, ROOT, HERE, connect, fb, json, sha

GUIDE = """# Independent checks

Start with README.txt. Follow its environment setup. For the CPU report and all
supporting checks, run this additional command in the unpacked directory.

    FORBIT_HOME="$PWD" OPENBLAS_NUM_THREADS=1 .venv/bin/python review.py

Only run code you trust. The first command in README.txt and review.py use the
same CPU reference. The additional command also hashes all supporting data and
recomputes pixel and TESS checks (including the multi-sector visit if present), SkyBoT comparisons and orbit fits where present.
The numerical sources in versions/ are the versions saved at run time. The check
uses the packaged current analysis code. GPU proposal records are hashed only in
this portable export. Repeating CUDA peak selection and first-pass screening
requires the station environment and its verify command.

All results are screening diagnostics. This packet conveys neither discovery
priority nor confirmation. Check all archive acknowledgements and rights before
redistributing. Supplemental cutouts are from STScI MAST, Kepler and TESS.
"""

REPLAY = """import sys
from pathlib import Path
sys.path.insert(0, "station")
import forbit as fb
import follow
from archive import sha
path=next(Path("runs").glob("*.json"))
report=fb.read(path)
fb.replay(path)
for item in Path("checks").glob("*.json"):
    rec=fb.read(item)
    kind=rec["kind"]
    if rec["run"]!=path.stem:raise ValueError("wrong run")
    for name,digest in rec["source"].items():
        if sha(Path("versions") / fb.identity(rec["source"]) / name)!=digest:raise ValueError("source hash")
    files=fb.files({k:v for k,v in rec["inputs"].items() if k!="gpu"})
    if kind=="gpu" or (kind.startswith("tess") and not "cut" in files):
        print("Record hashes verified only",kind)
        continue
    if kind=="orbits":new=follow.orbit_analysis(report,rec["result"]["links"],files)
    else:new=follow.compute(report,kind,files,rec["inputs"])
    if fb.identity(new)!=fb.identity(rec["result"]):raise ValueError(kind+" changed")
    print("Recomputed",kind)
for item in Path("watch").glob("*.json"):
    import monitor
    rec=fb.read(item)
    if rec["info"]["run"]!=path.stem:raise ValueError("wrong archive visit")
    for name,digest in rec["source"].items():
        if sha(Path("versions") / fb.identity(rec["source"]) / name)!=digest:raise ValueError("watch source hash")
    actual=monitor.evaluate(rec["info"],fb.files(rec["inputs"]))
    if fb.identity(actual)!=fb.identity(rec["result"]):raise ValueError("watch result changed")
    print("Recomputed TESS archive visit",len(actual["sectors"]),"sectors")
"""


def package(key):
    path = fb.resolve(key)
    doc = fb.read(path)
    src = ROOT / "exports" / (path.stem[:12] + ".zip")
    if not src.exists():
        fb.replay(path, True)
    out = src.with_name(path.stem[:12] + "-review.zip")
    tmp = out.with_suffix(".partial")
    shutil.copyfile(src, tmp)
    with zipfile.ZipFile(
        tmp, "a", compression=zipfile.ZIP_DEFLATED, compresslevel=2
    ) as z:
        if "runs/" + path.name not in z.namelist():
            raise ValueError("Wrong export")
        z.writestr("REVIEW.md", GUIDE)
        z.writestr("review.py", REPLAY)
        for name in ("follow.py", "common.py"):
            z.write(HERE / name, "station/" + name)
        c = connect()
        for row in c.execute("SELECT digest FROM checks WHERE id=?", (path.stem,)):
            file = DATA / (row[0] + ".json")
            rec = fb.read(file)
            z.write(file, "checks/" + file.name)
            for raw in fb.files(
                {k: v for k, v in rec["inputs"].items() if k != "gpu"}
            ).values():
                if "raw/" + raw.name not in z.namelist():
                    z.write(raw, "raw/" + raw.name)
            directory = DATA / "versions" / fb.identity(rec["source"])
            for name, digest in rec["source"].items():
                file = directory / name
                if sha(file) != digest:
                    raise ValueError("Archived source mismatch")
                if str(file.relative_to(DATA)) not in z.namelist():
                    z.write(file, str(file.relative_to(DATA)))
        if "kic" in doc["params"]:
            visit = c.execute(
                "SELECT digest FROM visits WHERE kic=?", (str(doc["params"]["kic"]),)
            ).fetchone()
            if visit:
                file = DATA / "watch" / (visit[0] + ".json")
                rec = fb.read(file)
                if rec["info"].get("run") == path.stem:
                    z.write(file, "watch/" + file.name)
                    for name in ("programs.py", "monitor.py", "science.py"):
                        z.write(HERE / name, "station/" + name)
                    for raw in fb.files(rec["inputs"]).values():
                        if "raw/" + raw.name not in z.namelist():
                            z.write(raw, "raw/" + raw.name)
                    directory = DATA / "versions" / fb.identity(rec["source"])
                    for name, digest in rec["source"].items():
                        srcfile = directory / name
                        if sha(srcfile) != digest:
                            raise ValueError("Visit source mismatch")
                        z.write(srcfile, str(srcfile.relative_to(DATA)))
        if "screen" in doc["params"]:
            val = c.execute(
                "SELECT doc FROM screens WHERE id=?", (doc["params"]["screen"],)
            ).fetchone()[0]
            if fb.identity(json.loads(val)) != doc["params"]["screen"]:
                raise ValueError("Changed screen")
            z.writestr("first-pass.json", val)
    tmp.replace(out)
    print(out, sha(out))


if __name__ == "__main__":
    import sys

    package(sys.argv[1])
