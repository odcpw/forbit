"""Download one public field and its PRF files, check blinded inputs, then rerun both arms."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from batch import roster, file, visit
from capture import CAP, read, require, sha, url
from plant import make
from predict import run, ARMS


def download(address, dest, limit, digest=None):
    with urlopen(
        Request(address, headers={"User-Agent": "fOrbit/1.0 public replay"}),
        timeout=100,
    ) as response:
        blob = response.read(limit + 1)
    require(
        len(blob) <= limit and (digest is None or sha(blob) == digest),
        f"size or checksum {dest.name}",
    )
    dest.write_bytes(blob)


def replay(root, field):
    [r] = [row for row in roster() if row["field"] == field]
    [sealed] = [v for v in read(HERE / "coverage.json")["rows"] if v["field"] == field]
    tickets = read(HERE / "inputs.json")
    predictions = read(HERE / "predictions.json")
    require(
        sha((HERE / "predictions.json").read_bytes())
        == (HERE / "predictions.sha256").read_text().strip(),
        "prediction seal",
    )
    for name in ("inputs", "coverage"):
        require(sha((HERE / f"{name}.json").read_bytes()) == predictions[name], name)
    keyfile = HERE / (r["split"] + "-key.json")
    require(
        keyfile.is_file(),
        "Exact planted-signal replay requires the private assignment file. Use check.py for public checks.",
    )
    require(
        sha(keyfile.read_bytes()) == read(HERE / "commitments.json")[r["split"]], "key"
    )
    k = read(keyfile)[field]
    download(url(r, r["sector"]), file(root, r), CAP)
    fresh = visit(root, r)
    # MAST may regenerate container metadata. Preserve the recorded hashes and
    # require identical geometry, timing, masks AND all in-memory scorer inputs.
    for key in ("archive", "product"):
        print(key, "identical" if fresh.get(key) == sealed.get(key) else "regenerated")
    require(
        all(
            fresh.get(k) == v
            for k, v in sealed.items()
            if k not in ("archive", "product")
        ),
        "changed coverage",
    )
    detector = f"cam{r['camera']}_ccd{r['ccd']}"
    (root / "prf" / detector).mkdir(parents=True)
    base = "https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/"
    grid = []
    for line in (HERE / "prf.sha256").read_text().splitlines():
        digest, rel = line.split()
        if Path(rel).parent == Path(detector):
            dest = root / "prf" / rel
            download(base + rel, dest, 500000, digest)
            grid.append((int(dest.name[-9:-5]), int(dest.name[-17:-13]), dest))
    require(len(grid) == 25, "PRF grid")
    dest = root / "blind"
    dest.mkdir()
    state = make(r, fresh, k, root, grid, dest)
    for role, token in k["ids"].items():
        require(state == tickets[token]["state"], "eligibility changed")
        _, result = run((root, token, tickets[token]))
        if state != "ok":
            print(role, state)
            continue
        truth = predictions["records"][token]
        cut = read(HERE / "thresholds.json")["cuts"]
        for arm in ARMS:

            def verdict(m):
                score = m["score"]
                return (
                    m.get("failure"),
                    m["choice"],
                    score is not None and score > cut[arm]["cut"],
                )

            require(
                verdict(result[arm]) == verdict(truth[arm]),
                f"{role} {arm} decision differs",
            )
        print(
            role,
            "identical input and decisions",
            "exact fits" if result == truth else "numerical fit differences",
        )


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        replay(Path(folder), sys.argv[1])
