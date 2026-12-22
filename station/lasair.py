"""Read-only subscriptions to public Lasair filters. Local offsets, no Kafka group writes."""

import hashlib
import json
import math
import re
import sys
import time
import zlib
from astropy.time import Time
from confluent_kafka import Consumer, TopicPartition
import reservoir as store
from common import utc

# Lasair public filters /41/ on ZTF and /59/, /1151/, /369/ plus Lightweight on LSST.
FEEDS = {
    "ztf": ("kafka.lsst.ac.uk", ["lasair_2Lightweight"]),
    "rubin": (
        "lasair-lsst-kafka_pub.lsst.ac.uk",
        [
            "lasair_1Lightweight_copy",
            "lasair_18dda1d5cc",
            "lasair_1128caf66d1c",
            "lasair_528FastTransientsHostless_23Mag",
        ],
    ),
}


def normalize(name, raw):
    r = json.loads(raw)
    if isinstance(r, dict) and "lasair_error" in r:
        # Producer quota notices are Kafka records, not astronomical alerts.
        raise BrokerNotice(str(r["lasair_error"])[:100])
    if name == "ztf":
        key, ra, dec = r["objectId"], r["ramean"], r["decmean"]
        stamp = (float(r["jdmax"]) - 2440587.5) * 86400
        label = str(r.get("classification") or "Alert")[:56]
    else:
        key, ra, dec = str(r["diaObjectId"]), r["ra"], r["decl"]
        source = r.get("alert") or {}
        mjd = r.get("lastDiaSourceMjdTai") or (source.get("diaSource") or {}).get(
            "midpointMjdTai"
        )
        if mjd is None:
            mjd = max(
                (s["midpointMjdTai"] for s in source.get("diaSourcesList", [])),
                default=r.get("r_latestMJD"),
            )
        stamp = float(Time(float(mjd), format="mjd", scale="tai").unix) if mjd else None
        label = "Rubin alert"
    ra, dec = float(ra), float(dec)
    if not (
        re.fullmatch("[A-Za-z0-9_-]{1,50}", key) and 0 <= ra < 360 and -90 <= dec <= 90
    ):
        raise ValueError("Invalid sky position")
    if stamp is not None and not (
        math.isfinite(stamp) and 1e9 < stamp < time.time() + 120
    ):
        raise ValueError("Invalid observation time")
    return key, ra, dec, utc(stamp) if stamp else None, label


class BrokerNotice(Exception):
    pass


def consume(name):
    guard = store.lock(name)
    host, topics = FEEDS[name]
    db = store.database(name)
    db.executescript("""
        create table if not exists packets(digest text unique,k text,ra real,dec real,observed text,
          label text,produced text,received text,topic text,part int,offset int,raw blob);
        create index if not exists incoming on packets(received);
        create index if not exists objects on packets(k,observed);
        create table if not exists positions(topic text,part int,next int,primary key(topic,part));
        create table if not exists notices(topic text primary key,produced text,message text,seen int);
    """)
    client = Consumer(
        {
            "bootstrap.servers": host + ":9092",
            "group.id": "forbit-local",
            "enable.auto.commit": False,
            "enable.auto.offset.store": False,
            "allow.auto.create.topics": False,
            "auto.offset.reset": "error",
            "queued.max.messages.kbytes": 16384,
        }
    )
    skipped = gaps = 0
    replay = store.HOME / (name + ".replay")
    try:
        assignment = []
        for topic in topics:
            meta = client.list_topics(topic, timeout=15).topics[topic]
            if meta.error:
                continue
            for part in meta.partitions:
                tp = TopicPartition(topic, part)
                lo, hi = client.get_watermark_offsets(tp, timeout=10)
                prior = db.execute(
                    "select next from positions where topic=? and part=?", (topic, part)
                ).fetchone()
                if prior:
                    gaps += max(0, lo - prior[0])
                tp.offset = max(lo, min(hi, prior[0])) if prior else max(lo, hi - 128)
                if replay.exists():
                    tp.offset = max(lo, tp.offset - 128)
                assignment.append(tp)
        if not assignment:
            raise RuntimeError("Public topics unavailable")
        client.assign(assignment)
        if replay.exists():
            with db:
                db.executemany(
                    "insert or replace into positions values(?,?,?)",
                    [(p.topic, p.partition, p.offset) for p in assignment],
                )
            replay.unlink()
        last = 0
        while guard:
            if not store.writable():
                store.status(name, "Storage pause")
                time.sleep(60)
                continue
            messages = client.consume(
                num_messages=4 if name == "rubin" else 64, timeout=2
            )
            if messages:
                store.trim(db, name, "packets", 512)
            # Decode and compress the bounded batch before taking the write
            # lock. Commit packets and broker offsets together as before.
            writes = []
            for m in messages:
                if m.error():
                    raise RuntimeError(str(m.error()))
                raw = m.value()
                try:
                    if not raw or len(raw) > (
                        12_000_000 if name == "rubin" else 512_000
                    ):
                        raise ValueError("Packet bounds")
                    entry = normalize(name, raw)
                except BrokerNotice as notice:
                    ts = m.timestamp()[1]
                    writes.append(
                        (
                            """insert into notices values(?,?,?,1)
                           on conflict(topic) do update set seen=seen+1,
                           produced=max(produced,excluded.produced), message=excluded.message""",
                            (
                                m.topic(),
                                utc(ts / 1000) if ts > 0 else utc(),
                                str(notice),
                            ),
                        )
                    )
                except (
                    KeyError,
                    TypeError,
                    ValueError,
                    OverflowError,
                    AttributeError,
                ):
                    skipped += 1
                else:
                    ts = m.timestamp()[1]
                    writes.append(
                        (
                            "insert or ignore into packets values(?,?,?,?,?,?,?,?,?,?,?,?)",
                            (
                                hashlib.sha256(raw).hexdigest(),
                                *entry,
                                utc(ts / 1000) if ts > 0 else None,
                                utc(),
                                m.topic(),
                                m.partition(),
                                m.offset(),
                                zlib.compress(raw, 1),
                            ),
                        )
                    )
                writes.append(
                    (
                        "insert or replace into positions values(?,?,?)",
                        (m.topic(), m.partition(), m.offset() + 1),
                    )
                )
            with db:
                for statement, parameters in writes:
                    db.execute(statement, parameters)
            if time.monotonic() - last >= 15:
                # Refresh broker metadata even on a night with no alerts.
                client.list_topics(assignment[0].topic, timeout=12)
                store.status(
                    name,
                    "Subscribed",
                    partitions=len(assignment),
                    topics=len(set(t.topic for t in assignment)),
                    skipped=skipped,
                    notices=[
                        dict(topic=t, produced=at, message=message, seen=seen)
                        for t, at, message, seen in db.execute(
                            "select * from notices order by topic"
                        )
                    ],
                    gaps=gaps,
                    used=store.used(db),
                    items=db.execute("select count(*) from packets").fetchone()[0],
                )
                last = time.monotonic()
    finally:
        client.close()


if __name__ == "__main__":
    name = sys.argv[1]
    try:
        consume(name)
    except Exception as exc:
        store.status(name, "Retrying", error=str(exc)[:128])
        raise
