"""Audit a deterministic sample of locally nominated numbered tracks with Horizons."""

from contextlib import closing
from pathlib import Path
import json
import sqlite3
import time
import sys
from local_match import DB, DIR, S, observations
import ephemeris_check as ep


DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"


def number(s):
    if len(s) != 5:
        return None
    if s[0] == "~" and all(k in DIGITS for k in s[1:]):
        return str(
            620000 + sum(DIGITS.index(k) * 62**i for i, k in enumerate(reversed(s[1:])))
        )
    if s[0] in DIGITS and s[1:].isdigit():
        return str(DIGITS.index(s[0]) * 10000 + int(s[1:]))
    return None


def sample(c):
    # Select 12 distinct hypotheses by hash, with no SkyBoT result for any member.
    rows = c.execute("""select a.*,unixepoch(a.observed) stamp,h.designation,h.arcsec,h.near,h.version
       from hits h join survey.fresh_alerts a using(feed,id,digest)
       where a.check_doc is null and a.companion is not null and h.near=1""").fetchall()
    lookup = {(r["feed"], r["id"]): r for r in rows}
    used = set()
    for feed, group in sorted(
        {(r["feed"], r["companion"]) for r in rows},
        key=lambda x: ep.digest(x[1].encode()),
    ):
        names = json.loads(group)
        rs = [lookup.get((feed, k)) for k in names]
        if len(set(names)) != 3 or None in rs or len({r["version"] for r in rs}) != 1:
            continue
        choices = {number(r["designation"]) for r in rs}
        if len(choices) != 1:
            continue
        k = choices.pop()
        if not k or k in used:
            continue
        rs.sort(key=lambda r: r["stamp"])
        if not rs[0]["stamp"] < rs[1]["stamp"] < rs[2]["stamp"]:
            continue
        observations(feed, rs)

        def entry(r):
            raw = json.loads(r["raw"])
            jd = (
                float(raw["lastmjd"]) + 2400000.5
                if feed == "ZTF"
                else float(
                    ep.Time(raw["r:midpointMjdTai"], format="mjd", scale="tai").utc.jd
                )
            )
            return dict(
                id=r["id"],
                ra=r["ra"],
                dec=r["dec"],
                jd=jd,
                local=r["arcsec"],
                digest=r["digest"],
            )

        used.add(k)
        yield dict(
            site=ep.SITES[feed][0],
            numbers=[k],
            version=rs[0]["version"],
            samples=[entry(r) for r in rs],
        )


def main(action):
    path = DIR / "audit.json"
    with closing(sqlite3.connect(DB.as_uri(), uri=True)) as c:
        c.row_factory = sqlite3.Row
        c.execute(
            "attach database ? as survey", ((S / "index.db").as_uri() + "?mode=ro",)
        )
        if action == "freeze":
            import itertools

            data = list(itertools.islice(sample(c), 12))
            ep.require(len(data) == 12, "need twelve groups")
            with path.open("x") as f:
                json.dump(data, f, sort_keys=True)
            print("locked", ep.digest(path.read_bytes()), flush=True)
            return
        ep.require(action == ep.digest(path.read_bytes()), "wrong lock")
        for a in json.loads(path.read_bytes()):
            key = ep.digest(json.dumps(a, sort_keys=True).encode())
            old = c.execute("select doc from audits where g=?", (key,)).fetchone()
            if old:
                doc = json.loads(old[0])
            else:
                try:
                    # Feed only a numbered body, site and epochs. No names or photometry.
                    with Path(ep.__file__).open("rb") as lock:
                        ep.fcntl.flock(lock, ep.fcntl.LOCK_EX)
                        doc = ep.evaluate(a, ep.fetch(ep.url_for(a)))
                except (OSError, ValueError, KeyError) as e:
                    print("unavailable", str(e)[:80], flush=True)
                    continue
                with c:
                    c.execute(
                        "insert into audits values(?,?)",
                        (key, json.dumps(doc, allow_nan=False)),
                    )
                time.sleep(2)
            print(
                doc["number"],
                round(max(v["local"] for v in doc["samples"]), 3),
                round(doc["max_arcsec"], 3),
                doc["state"],
                flush=True,
            )


if __name__ == "__main__":
    main(sys.argv[1])
