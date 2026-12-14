"""Reproducible closed-study exports. Only the anonymized v1 scorer goes to Sites."""

import hashlib, io, json, zipfile
from contextlib import closing
from common import HERE
import cycle_replay
import reservoir as store


def archive(files):
    files["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {name}\n" for name, data in files.items()
    ).encode()
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w") as z:
        for name, contents in files.items():
            z.writestr(
                zipfile.ZipInfo(name), contents, compress_type=zipfile.ZIP_DEFLATED
            )
    return out.getvalue()


def community(number):
    with zipfile.ZipFile(io.BytesIO(cycle_replay.package(number))) as z:
        b = json.loads(z.read("batch.json"))
        source = z.read("replay.py").decode()
    # Replace host identifiers with unlinkable indices after checking the originals.
    expected = b["result"]["digest"]
    cycle_replay.verify(b, expected)
    b["hosts"] = [
        dict(kic=i, gaia=i, sha256=h["sha256"]) for i, h in enumerate(b["hosts"])
    ]
    cycle_replay.verify(b, expected)
    check = (
        source[: source.index("def package(")]
        + source[source.index('if __name__ == "__main__"') :]
    )
    return archive(
        {
            "replay.py": check.encode(),
            "batch.json": json.dumps(b, allow_nan=False).encode(),
            "README.md": (
                f"# fOrbit · closed batch {number}\n\nUnzip and run with Python 3.10 or later.\n\n"
                f"`python replay.py {expected}`\n\n"
                "Compare the measurement digest with the public history. Each row contains paired measured predictions, "
                "injection truth, time bounds and control triggers. Host IDs are local row numbers. Raw input hashes "
                "are retained. This check reproduces the statistical comparison. It cannot independently establish "
                "host identity, repeat the GPU search or justify promotion. Skips count as misses. The extra column "
                "counts new triggers only. Early batches are descriptive, with no confirmatory significance budget.\n"
            ).encode(),
        }
    )


def comparison():
    with closing(store.read(store.path("comparison"))) as c:
        final = c.execute("select digest,summary from final").fetchone()
        if not final:
            raise ValueError("Sealed comparison")
        version, raw = c.execute("select version,doc from protocol").fetchone()
        protocol = json.loads(raw)
        rows = [
            json.loads(row)
            for (row,) in c.execute(
                "select record from hosts where eligible=1 order by serial"
            )
        ]
    from comparison_stats import identity, quantify

    plan = protocol["plan"]
    if identity(rows) != final[0] or identity(quantify(rows, plan)) != identity(
        json.loads(final[1])
    ):
        raise ValueError("Closed record mismatch")
    data = dict(
        rows=rows,
        plan=plan,
        summary=json.loads(final[1]),
        protocol=protocol,
        version=version,
    )
    files = {
        "comparison.json": json.dumps(data, allow_nan=False).encode(),
        "README.md": (
            f"# fOrbit · paired blind comparison\n\nRun with Python and SciPy from this directory.\n\n"
            f"`python comparison_stats.py {identity(data)}`\n\n"
            f"Locked method {version}. Measurement digest {final[0]}. The offline analysis scores predictions "
            "and evaluates all gates. The archive includes source hashes, study code and input identities. "
            "Raw KBonus light curves and a CUDA environment are separate dependencies for a detector rerun. "
            "Any review or scientific claim requires independent confirmation.\n"
        ).encode(),
    }
    for name in (
        "comparison_stats.py",
        "pulse_v2.py",
        "comparison.py",
        "pulse_trial.py",
        "pulse_bank.py",
        "gpu.py",
        "screen.py",
        "fold.cu",
        "science.lock",
    ):
        path = "station/" + name
        data = (HERE.parent / "paired" / path).read_bytes()
        if hashlib.sha256(data).hexdigest() != protocol["files"][path]:
            raise ValueError("Unverified source")
        files[name] = data
    return archive(files)


def locked_protocol():
    """Publish the precommitted inputs to the hash and scoring code, with no enrolments or outcomes."""
    with closing(store.read(store.path("comparison"))) as db:
        version, start, raw = db.execute(
            "select version,start,doc from protocol"
        ).fetchone()
    record = json.loads(raw)
    key = {
        k: record[k]
        for k in ("plan", "files", "deps", "cupy", "driver", "runtime", "fft", "arrays")
    }
    scorer = (HERE.parent / "paired/station/comparison_stats.py").read_bytes()
    if (
        cycle_replay.digest(key) != version
        or hashlib.sha256(scorer).hexdigest()
        != key["files"]["station/comparison_stats.py"]
    ):
        raise ValueError("Protocol changed")
    verify = b"""import hashlib,json,sys
from pathlib import Path
p=json.loads(Path("protocol.json").read_bytes())
if hashlib.sha256(json.dumps(p,sort_keys=True,allow_nan=False).encode()).hexdigest()!=sys.argv[1]:
    raise SystemExit("protocol mismatch")
if hashlib.sha256(Path("comparison_stats.py").read_bytes()).hexdigest()!=p["files"]["station/comparison_stats.py"]:
    raise SystemExit("scorer mismatch")
print("Protocol and scorer match")
"""
    return archive(
        {
            "protocol.json": json.dumps(key, indent=2).encode(),
            "comparison_stats.py": scorer,
            "verify.py": verify,
            "README.md": (
                f"# fOrbit · paired pulse comparison\n\nLocked {start} UTC. Check with Python from this folder.\n\n"
                f"`python verify.py {version}`\n\n"
                "The public commitment identifies the method, software, scoring rules and runtime. No target identifiers or interim "
                "measurements are included. The final paired analysis requires SciPy and the closed measurements.\n"
            ).encode(),
        }
    )


if __name__ == "__main__":
    import sys

    sys.stdout.buffer.write(
        locked_protocol() if sys.argv[1] == "protocol" else community(int(sys.argv[1]))
    )
