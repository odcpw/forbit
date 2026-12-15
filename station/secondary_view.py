"""Read-only access to exploratory leads. No admission to the survey or outreach."""

from contextlib import closing
import json

from common import fb
import reservoir as store

NAME = "secondary"


def reserved_gaia(index):
    # Only identity columns, never study measurements or outcomes.
    reserved = {
        g
        for (g,) in index.execute(
            "select gaia from coverage join sealed_test using(kic) where gaia is not null"
        )
    }
    for name, table in (("analysis", "blind"), ("comparison", "hosts")):
        if store.path(name).exists():
            with closing(store.read(store.path(name))) as db:
                reserved.update(
                    g for (g,) in db.execute(f"select gaia from {table}") if g
                )
    return reserved


def eligible(index, k, reserved):
    if (
        not k.isdecimal()
        or str(int(k)) != k
        or int(fb.identity(["independent", k])[:8], 16) % 8 < 3
    ):
        return False
    if index.execute("select 1 from sealed_test where kic=?", (k,)).fetchone():
        return False
    row = index.execute("select gaia from coverage where kic=?", (k,)).fetchone()
    return row is not None and row[0] not in reserved


def catalogue(index, k, signals):
    gaia, links = index.execute(
        "select gaia,links from coverage where kic=?", (k,)
    ).fetchone()
    matches = []
    for link in json.loads(links or "[]"):
        period = link.get("period")
        if not period or period <= 0:
            continue
        for signal in signals:
            ratio = signal["period"] / period
            for factor in (1, 2, 3, 4, 0.5, 1 / 3, 0.25, 2 / 3, 1.5):
                if abs(ratio / factor - 1) < 0.001:
                    matches.append(
                        dict(channel=signal["channel"], factor=factor, entry=link)
                    )
                    break
    return gaia, matches


def summary(index, kic=None):
    status = store.HOME / (NAME + ".json")
    if not status.exists() or not store.path(NAME).exists():
        return dict(state="Awaiting first scan", leads=[])
    report = json.loads(status.read_text())
    reserved = reserved_gaia(index)
    grouped = {}
    with closing(store.read(store.path(NAME))) as db:
        version = report["version"]
        rows = db.execute(
            """select k,digest,channel,stamp,period from leads
            where version=? and (? is null or k=?) order by stamp desc, k, channel""",
            (version, kic, kic),
        ).fetchall()
        for k, digest, channel, stamp, period in rows:
            if not eligible(index, k, reserved):
                continue
            entry = grouped.setdefault(k, dict(k=k, stamp=stamp, signals=[]))
            entry["signals"].append(dict(channel=channel, period=period, digest=digest))
        for k, entry in grouped.items():
            signals = entry["signals"]
            entry["gaia"], entry["matches"] = catalogue(index, k, signals)
            if kic:
                entry["evidence"] = [
                    json.loads(doc)
                    for (doc,) in db.execute(
                        "select doc from leads where version=? and k=? order by channel",
                        (version, k),
                    )
                ]
                entry["protocol"] = json.loads(
                    db.execute(
                        "select doc from protocols where version=?", (version,)
                    ).fetchone()[0]
                )
    return dict(report, leads=list(grouped.values()))
