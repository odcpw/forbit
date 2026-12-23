"""Summarize agreements on public catalogue IDs. Never export the alert roster."""

import json
import sqlite3
import sys
from contextlib import closing
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "station"))
from local_match import S, DIR, DB
from asteroid_audit import number


def report():
    status = json.loads((DIR / "status.json").read_bytes())
    out = Counter()
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as c:
        c.execute(
            "attach database ? as survey", ((S / "index.db").as_uri() + "?mode=ro",)
        )
        rows = c.execute(
            """select h.designation,h.near,a.check_doc,h.arcsec from hits h
        join survey.fresh_alerts a using(feed,id,digest)
        where a.check_doc is not null and h.feed='ZTF' and h.version=?""",
            (status["version"],),
        )
        recovered = []
        for code, n, d, arc in rows:
            a = json.loads(d)["matches"]
            out["overlap"] += 1
            if a and not n:
                out["sky_only"] += 1
            if not a and n:
                out["local_only"] += 1
            if not a and not n:
                out["neither"] += 1
            if n and a:
                out["both"] += 1
            if n == 1 and len(a) == 1:
                first = a[0]["name"].split()[0]
                if not first.isdigit() or not number(code):
                    out["no_number"] += 1
                elif number(code) == first:
                    out["agree"] += 1
                    if first == "152742":
                        recovered.append(arc)
                else:
                    out["disagree"] += 1
        audits = []
        for (row,) in c.execute("select doc from audits"):
            d = json.loads(row)
            audits.append(
                dict(
                    body=d["number"],
                    site=d["site"],
                    response=d["jpl_sha256"],
                    max_jpl=d["max_arcsec"],
                    max_local=max(x["local"] for x in d["samples"]),
                )
            )
    return dict(
        status=status,
        ztf=out,
        regression=recovered,
        initial_tracks=sorted(audits, key=lambda d: d["body"]),
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=2, sort_keys=True))
