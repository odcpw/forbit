"""Private, digest-bound specialist handoff. No network transport or web mutations."""

import argparse
import json
import os
import re
import shutil
import tempfile
import time
from datetime import datetime
from pathlib import Path
from urllib.parse import urlsplit

from common import DATA, HERE, connect, fb, sha, utc, write_json
import investigate
import replication

HOME = DATA / "expert"
CHECKS = {
    "Kepler": [
        "ExoFOP and aliases",
        "SIMBAD and VSX",
        "ADS and web search",
        "Pixel localization and neighboring binaries",
        "Independent timing and alternative models",
    ],
    "Infrared": [
        "Independent W3 image inspection",
        "Background motion and galaxies",
        "Stellar SED, dust and artifact analysis",
    ],
    "Companions": [
        "Independent radial velocities",
        "Scan-law aliases and parallax bias",
        "Luminous or triple system alternatives",
    ],
    "Fading": [
        "Independent images and depth limits",
        "Blending and archival variability",
        "VSX and instrument changes",
    ],
    "TESS": [
        "Independent sector and host localization",
        "ExoFOP, binaries and centroid tests",
    ],
    "Motion": [
        "Independent multi-night astrometry",
        "SkyBoT, JPL and MPC identification",
        "Orbit residuals, observatory and ADES review",
    ],
}
COMMON = [
    "Independent reproduction",
    "Calibrated false alarms, selection effects and negative controls",
    "Independent data provenance and host localization",
    "Cross-program aliases and prior contacts",
    "Prior literature and discovery credit",
    "Alternative explanations",
    "Scientific value and remaining uncertainty",
    "Figure, data rights and attribution",
]


def init(c):
    c.execute("""create table if not exists expert_log(
      lane text,target text,digest text,bundle text,action text,stamp text,note text)""")
    c.execute("""create unique index if not exists one_approval on expert_log(lane,target)
                 where action='approved'""")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def eligible(c, key):
    import lab_review

    doc = lab_review.packet(c, key)
    lane = doc["program"]
    e = doc["evidence"]
    require(
        lane in CHECKS and doc["disposition"] == "review" and not e.get("blockers"),
        "Scientific hold. Inspect the current evidence in Lab.",
    )
    require(
        doc["software"] == lab_review.source_hashes(), "Review methods have changed"
    )
    require(doc["review"]["transmission"] == "disabled", "Unexpected transport setting")
    require(
        not c.execute(
            "select 1 from expert_log where lane=? and target=? and action='approved'",
            (lane, doc["target"]),
        ).fetchone(),
        "This target already has an approved handoff",
    )
    if lane == "Kepler":
        import metrics

        f = e["prefilter"]
        require(
            f and not f["holds"] and f["status"] == "Internal shortlist",
            "Kepler prefilter failed",
        )
        require(
            all(r["expires"] > time.time() for r in f["records"].values()),
            "Catalogue checks expired",
        )
        require(
            0
            <= time.time() - datetime.fromisoformat(e["survey_stamp"]).timestamp()
            < 9 * 86400,
            "Stale coverage survey",
        )
        current = metrics.info(c, {"kic": f["target"]["kic"]})
        require(
            current["evidence"]["run"] == e["run"]
            and current["version"] == e["survey"]
            and current["prefilter"] == f
            and current["vetting"] == e["vetting"]
            and current["adjustment"] == e["adjustment"]
            and not current["review"]["blockers"]
            and current["plan"]["id"] == e["prediction"]
            and current["replication"] == e["replication"]
            and current["replication"]["private_route"]
            and current["models"] == e["models"]
            and current["models"]
            and not current["models"]["result"]["holds"]
            and f["shape"].get("phase_locked"),
            "Kepler evidence changed or failed. Wait for a fresh Lab record.",
        )
        require(
            all(
                name in f["records"] and "value" in f["records"][name]
                for name in ("Gaia", "SIMBAD", "VSX", "ExoFOP")
            ),
            "Incomplete cross-checks",
        )
        n = c.execute("select count(*) from screens where trials>0").fetchone()[0]
        live = metrics.multiplicity(c, n).get(f["target"]["kic"])
        require(live == e["adjustment"] and live, "Search calibration changed")
        if e["replication"]["sealed"]:
            require(
                replication.current(c, e["prediction"], verify=True)
                == e["replication"]["sealed"],
                "Changed independent test",
            )
        require(investigate.lookup("benchmark", {}), "Missing recovery controls")
    if lane == "TESS":
        import field_catalogue
        field = field_catalogue.check(c, e["lead"])
        require(
            field == e.get("local_catalogue") and not field_catalogue.hold(field),
            "TESS catalogue evidence changed, incomplete or has a period match",
        )
    if lane == "Companions":
        deep = e.get("deep")
        require(
            deep
            and deep["extended"]
            and not deep["register"]
            and deep["gaia"].get("eclipse_id") == ""
            and not deep["holds"]
            and e.get("field_check")
            and not e["field_check"]["holds"]
            and deep["velocity"]["status"] == "Consistent with fixed orbit",
            "Companion follow-up missing or unresolved",
        )
    if lane == "Infrared":
        image = e.get("imaging")
        require(
            image
            and image == investigate.lookup(lane, e["row"])
            and image["result"]["sed"]
            and not image["result"]["holds"],
            "Image or SED evidence incomplete",
        )
    if lane == "Motion":
        require(
            e.get("links") and e["skybot"].get("matches") is not None,
            "Missing linkage or SkyBoT evidence",
        )
    return doc


def checklist(doc):
    return CHECKS[doc["program"]] + COMMON


def form(doc):
    return dict(
        packet=fb.identity(doc),
        target=doc["target"],
        purpose="private measurement request",
        reviewer="",
        independent_reviewer="",
        strongest_objection="",
        discriminating_measurement="",
        reproduction_zip="",
        reproduction_sha256="",
        recipient="",
        expertise="",
        question="",
        finding="",
        limitation="",
        private_link="",
        checks={
            name: dict(verified=False, source="", finding="") for name in checklist(doc)
        },
        figure="" if doc["program"] != "Kepler" else "automatic",
    )


def valid_text(value):
    return (
        isinstance(value, str)
        and bool(value.strip())
        and not any(ord(c) < 32 for c in value)
    )


def validate(doc, review):
    require(
        review.get("target") == doc["target"] and review["packet"] == fb.identity(doc),
        "Wrong evidence",
    )
    require(
        review.get("purpose") == "private measurement request",
        "No discovery submission route",
    )
    for field in (
        "independent_reviewer",
        "strongest_objection",
        "discriminating_measurement",
        "reviewer",
        "recipient",
        "expertise",
        "question",
        "finding",
        "limitation",
        "private_link",
    ):
        require(valid_text(review.get(field)), "Missing " + field)
    require(
        review["reviewer"].strip().casefold()
        != review["independent_reviewer"].strip().casefold(),
        "Independent review required",
    )
    require(
        re.fullmatch("[a-f0-9]{64}", review.get("reproduction_sha256", "")),
        "Missing checked replay archive hash",
    )
    url = urlsplit(review["private_link"])
    require(
        url.scheme == "https" and url.hostname and not url.username,
        "Use an existing private HTTPS link",
    )
    require(
        re.fullmatch(r"[^,;<>@\s]+@[^,;<>@\s]+\.[^,;<>@\s]+", review["recipient"]),
        "Specify one specialist address",
    )
    for name in checklist(doc):
        item = review["checks"].get(name, {})
        require(
            item.get("verified") is True
            and valid_text(item.get("source"))
            and valid_text(item.get("finding")),
            "Unresolved check — " + name,
        )


def brief(doc, review):
    e = doc["evidence"]
    stats = ""
    if doc["program"] == "Kepler":
        f = e["prefilter"]
        fit = f["shape"]["timing"]
        duration = f["shape"]["early"]
        depth = e["statistics"]["depth"]
        offsets = ", ".join(f"Q{o['quarter']} {o['offset']}″" for o in f["offsets"])
        stats = (
            f"RA {e['ra']:.7f}°, Dec {e['dec']:+.7f}°. Kepler timing fit gives a period of "
            f"{fit['period']:.8f} d (formal error {fit['period_error_s']} s) and epoch "
            f"BKJD {fit['epoch']:.7f} (formal error {fit['epoch_error_s']} s). "
            f"Early trapezoid duration {duration['hours']} ± {duration['hours_error']} h. "
            f"Event depth {depth['depth']:.1f} ± {depth['error']:.1f} ppm. "
            f"Image offsets {offsets}. Gaia DR3 RUWE {f['records']['Gaia']['value']['ruwe']:.3f}. "
            "We checked KOI, TCE, TOI, the Kepler binary catalogue, ExoFOP, SIMBAD, VSX and prior reports.\n\n"
        )
    return (
        f"Private review request for {doc['target']}\n\n{review['finding']}\n\n{stats}"
        f"Strongest objection — {review['strongest_objection']}\n"
        f"Proposed measurement — {review['discriminating_measurement']}\n"
        f"Remaining uncertainty — {review['limitation']}\n\n{review['expertise']} "
        f"{review['question']}\n\nReproducible evidence — {review['private_link']}\n"
        "This is a candidate. We make no claim of discovery.\n"
    )


def stage(c, review):
    key = review["packet"]
    doc = eligible(c, key)
    validate(doc, review)
    draft = brief(doc, review)
    require(
        len(draft.split()) <= 180, "Shorten the specialist note to 180 words or fewer"
    )
    HOME.mkdir(mode=0o700, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=HOME) as tmp:
        folder = Path(tmp)
        import zipfile

        source = Path(review["reproduction_zip"])
        require(
            source.is_file() and sha(source) == review["reproduction_sha256"],
            "Missing or changed reproduction archive",
        )
        dest = folder / "independent-replay.zip"
        shutil.copyfile(source, dest)
        require(
            sha(dest) == review["reproduction_sha256"] and zipfile.is_zipfile(dest),
            "Invalid copy",
        )
        with zipfile.ZipFile(dest) as z:
            require(
                any(not x.is_dir() and x.file_size for x in z.infolist())
                and z.testzip() is None,
                "Invalid reproduction archive",
            )
        write_json(folder / "review.json", review)
        write_json(folder / "evidence.json", doc)
        (folder / "draft.txt").write_text(draft)
        if doc["program"] == "Kepler":
            import figure, package

            (folder / "figure.png").write_bytes(figure.png(key))
            raw = package.package(doc["evidence"]["run"])
            shutil.copyfile(raw, folder / "replay.zip")
            for record in doc["evidence"]["prefilter"]["records"].values():
                ref = record["source"]
                shutil.copyfile(
                    fb.files({"catalogue": ref})["catalogue"], folder / ref["sha256"]
                )
        else:
            path = Path(review["figure"])
            require(
                path.is_file()
                and path.stat().st_size <= 5_000_000
                and path.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"),
                "Review a PNG figure first",
            )
            shutil.copyfile(path, folder / "figure.png")
        e = doc["evidence"]
        for job in (e.get("imaging"), e.get("models")):
            if job:
                for ref in job["raw"]:
                    shutil.copyfile(
                        fb.files({"input": ref})["input"], folder / ref["sha256"]
                    )
        if doc["program"] == "Kepler":
            write_json(folder / "controls.json", investigate.lookup("benchmark", {}))
            sealed = e["replication"]["sealed"]
            if sealed:
                shutil.copyfile(
                    fb.files({"test": {"sha256": sealed["input"]}})["test"],
                    folder / "independent.csv",
                )
                for name in ("digest", "commitment", "registration"):
                    shutil.copyfile(
                        DATA / (sealed[name] + ".json"),
                        folder / (sealed[name] + ".json"),
                    )
        manifest = dict(
            packet=key,
            created=utc(),
            revision=time.time_ns(),
            policy=sha(HERE / "expert.py"),
            files={p.name: sha(p) for p in folder.iterdir()},
        )
        bundle = fb.identity(manifest)
        write_json(folder / "manifest.json", manifest)
        folder.rename(HOME / bundle)
    return bundle


def approve(c, bundle):
    require(re.fullmatch("[a-f0-9]{64}", bundle), "Use the exact bundle digest")
    folder = HOME / bundle
    manifest = json.loads((folder / "manifest.json").read_text())
    require(
        fb.identity(manifest) == bundle
        and manifest["policy"] == sha(HERE / "expert.py"),
        "Changed manifest or policy",
    )
    require(
        0
        <= time.time() - datetime.fromisoformat(manifest["created"]).timestamp()
        < 7 * 86400,
        "Review expired",
    )
    require(
        {p.name: sha(p) for p in folder.iterdir() if p.name != "manifest.json"}
        == manifest["files"],
        "Changed private bundle",
    )
    with c:
        c.execute("begin immediate")
        doc = eligible(c, manifest["packet"])
        validate(doc, json.loads((folder / "review.json").read_text()))
        c.execute(
            "insert into expert_log values(?,?,?,?,?,?,?)",
            (
                doc["program"],
                doc["target"],
                manifest["packet"],
                bundle,
                "approved",
                utc(),
                "Manual release only",
            ),
        )


def record(c, bundle, action, note):
    require(valid_text(note), "Record the exchange or correction")
    with c:
        c.execute("begin immediate")
        row = c.execute(
            "select lane,target,digest from expert_log where bundle=? and action='approved'",
            (bundle,),
        ).fetchone()
        require(row, "No approval for this bundle")
        contacted = c.execute(
            "select 1 from expert_log where bundle=? and action='contacted'", (bundle,)
        ).fetchone()
        require(
            bool(contacted) == (action != "contacted"),
            "Record first contact once, before replies",
        )
        c.execute(
            "insert into expert_log values(?,?,?,?,?,?,?)",
            (*row, bundle, action, utc(), note),
        )


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="operation", required=True)
    sub.add_parser("queue")
    sub.add_parser("form").add_argument("packet")
    sub.add_parser("stage").add_argument("review", type=Path)
    sub.add_parser("approve").add_argument("bundle")
    log = sub.add_parser("record")
    log.add_argument("bundle")
    log.add_argument("action", choices=["contacted", "reply", "correction", "closed"])
    log.add_argument("note")
    args = p.parse_args()
    c = connect()
    init(c)
    if args.operation == "queue":
        for row in c.execute(
            "select lane,target,digest from lab_result where state='review'"
        ):
            try:
                eligible(c, row[2])
            except (ValueError, KeyError, OSError, TypeError):
                continue
            print(*row)
    elif args.operation == "form":
        print(json.dumps(form(eligible(c, args.packet)), indent=2))
    elif args.operation == "stage":
        print(HOME / stage(c, json.loads(args.review.read_text())))
    elif args.operation == "approve":
        import sys

        require(sys.stdin.isatty(), "Interactive manual approval only")
        require(re.fullmatch("[a-f0-9]{64}", args.bundle), "Invalid bundle digest")
        review = json.loads((HOME / args.bundle / "review.json").read_text())
        print((HOME / args.bundle / "draft.txt").read_text())
        require(
            input("Confirm reviewed draft by typing the single recipient address: ")
            == review["recipient"],
            "Approval cancelled",
        )
        approve(c, args.bundle)
        print("Approved for one manual handoff. Nothing sent.")
    else:
        record(c, args.bundle, args.action, args.note)
        print("Recorded locally. Nothing sent.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError) as exc:
        raise SystemExit("Held — " + str(exc)) from exc
