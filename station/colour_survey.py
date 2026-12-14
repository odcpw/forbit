"""Private shadow detector. It has no write path to the survey or promotion workflow."""

import hashlib
import json
import time
import zlib
from contextlib import closing
from pathlib import Path

import numpy as np
import scipy
import astropy
from common import archive_sources, fb, sha, utc, HERE
import reservoir as store
import colour_model as model
import colour_objects as objects
from deep_archive import sampling

NAME = "colours"
P = model.PLAN
PHASES = ("fit", "calibration", "test")
SOURCES = (
    Path(__file__),
    Path(model.__file__),
    Path(objects.__file__),
    HERE / "science.lock",
)
ENV = dict(numpy=np.__version__, scipy=scipy.__version__, astropy=astropy.__version__)


def pack(obj):
    return zlib.compress(
        json.dumps(obj, allow_nan=False, separators=(",", ":")).encode(), 3
    )


def load(blob):
    return json.loads(zlib.decompress(blob))


def init(db, source):
    db.executescript("""
      create table if not exists protocol(version text primary key,doc text);
      create table if not exists visits(id integer primary key,role text,info text,original blob,records blob,ranking blob);
      create table if not exists final(id integer primary key check(id=1),result text);
      create table if not exists history(id integer primary key,field int,anchor text,events blob);
      create table if not exists aliases(name text,event int,primary key(name,event)) without rowid;
      create index if not exists alias_event on aliases(event);
    """)
    version = fb.identity(archive_sources(SOURCES))
    row = db.execute("select version,doc from protocol").fetchone()
    if row:
        doc = json.loads(row[1])
        if (
            row[0] != version
            or doc["environment"] != ENV
            or model.digest(P) != model.digest(doc["plan"])
        ):
            raise ValueError("Study locked to another implementation")
        return doc
    cutoff, start = source.execute(
        "select coalesce(max(id),0),unixepoch() from fields"
    ).fetchone()
    doc = dict(
        version=version,
        plan=P,
        environment=ENV,
        cutoff=cutoff,
        sampling=sampling(),
        start=start,
        collector=fb.identity(
            {k: sha(HERE / k) for k in ("deep_archive.py", "wavelengths.py")}
        ),
    )
    with db:
        db.execute("insert into protocol values(?,?)", (version, json.dumps(doc)))
    return doc


def counts(db):
    total = {k: dict(bright=0, dark=0) for k in PHASES}
    for role, info in db.execute(
        "select role,info from visits where original is not null"
    ):
        total[role][json.loads(info)["tag"].split("/")[0]] += 1
    phase = next((k for k in PHASES if sum(total[k].values()) < P[k]), "complete")
    return total, phase


def assign(db, doc, info, n):
    if info["kind"] == "Reference":
        return "reference"
    if any(
        model.distance(info["center"], json.loads(s)["center"]) < P["field_gap_deg"]
        for (s,) in db.execute(
            "select info from visits where role in ('calibration','test')"
        )
    ):
        return "buffer"
    if info["kind"] != "DESI" or n < P["per_field"]:
        return "explore"
    total, role = counts(db)
    if role == "complete":
        return "explore"
    if int(model.digest([P["seed"], info["tag"]]), 16) % 5 == 0:
        return "explore"
    if total[role][info["tag"].split("/")[0]] >= P[role] // 2:
        return "explore"
    if info["id"] <= doc["cutoff"] or info["started"] <= doc["start"]:
        return "explore"
    for (s,) in db.execute("select info from visits"):
        other = json.loads(s)
        if model.distance(info["center"], other["center"]) < P["field_gap_deg"]:
            return "explore"
    return role


def read_field(source, i):
    # Snapshot a single closed field, releasing the reader before processing it.
    with source:
        source.execute("begin")
        meta = source.execute(
            "select kind,tag,ra,dec,started,closed,version,pairs from fields where id=?",
            (i,),
        ).fetchone()
        kind, tag, ra, dec, start, end, version, blob = meta
        contract = source.execute(
            "select sampling from readers where version=?", (version,)
        ).fetchone()
        info = dict(
            id=i,
            kind=kind,
            tag=tag,
            center=[ra, dec],
            started=start,
            closed=end,
            reader=version,
            sampling=contract[0] if contract else None,
        )
        data = source.execute(
            "select source,products from products where field=?", (i,)
        ).fetchall()
        fits = source.execute(
            "select hash,url,raw from downloads where field=? and source='DESI' and url like '%.fits'",
            (i,),
        ).fetchall()
    if blob is None:
        return info, None, None, None
    products = {s: load(p) for s, p in data}
    raw = None
    if "DESI" in products:
        if len(fits) != 1:
            raise ValueError("Missing original spectrum table")
        info["hash"], info["url"], raw = fits[0]
        if hashlib.sha256(zlib.decompress(raw)).hexdigest() != info["hash"]:
            raise ValueError("Corrupt DESI archive")
    return info, products, load(blob), raw


def recent(db):
    return [
        (json.loads(info), load(records))
        for info, records in db.execute(
            "select info,records from visits where records is not null order by id desc limit 48"
        )
    ]


def score(info, rows, bank):
    separate = []
    centers = [info["center"]]
    for other, peers in bank:
        if all(
            model.distance(p, other["center"]) >= P["field_gap_deg"] for p in centers
        ):
            separate.append((other, peers))
            centers.append(other["center"])
    results, stats = objects.rank(rows, separate)
    return dict(
        results=results, stats=stats, bank=[other["id"] for other, _ in separate]
    )


def step(db, source, doc, i):
    info, products, pairs, raw = read_field(source, i)
    if (
        i > doc["cutoff"]
        and info["kind"] == "DESI"
        and (products is None or info["sampling"] != doc["sampling"])
    ):
        raise ValueError("Unobserved field or collector change after lock")
    rows = model.extract(zlib.decompress(raw), info) if raw else []
    if info["kind"] == "DESI" and products is not None and not raw:
        raise ValueError("DESI field without photometry")
    role = assign(db, doc, info, len(rows)) if products is not None else "expired"
    info["role"] = role
    if role in PHASES:
        sample = rows[: P["per_field"] if role == "test" else P["max_fit"]]
        info["selection"] = model.digest(sample)
    else:
        raw = None
    records = ranking = None
    updates = []
    histories = []
    if role in ("fit", "explore"):
        entries, rejected = objects.assemble(
            products, pairs, {v["id"]: v for v in rows}
        )
        for obj in entries:
            events = objects.epochs(obj)
            if events:
                aliases = {k + ":" + v["id"] for k, v in obj["members"].items()}
                histories.append((obj["key"], pack(events), aliases))
        info.update(
            objects=len(entries),
            rejected=rejected,
            photometry=len(rows),
            linked=sum(len(obj["members"]) > 1 for obj in entries),
        )
        bank = recent(db)
        records = pack(entries)
        ranking = pack(score(info, entries, bank))
        # Revisit early open fields as enough independent peers become available.
        if 3 <= len(bank) <= 10:
            for old, items in bank:
                updates.append(
                    (pack(score(old, items, [(info, entries)] + bank)), old["id"])
                )
    with db:
        db.execute(
            "insert into visits values(?,?,?,?,?,?)",
            (i, role, json.dumps(info), raw, records, ranking),
        )
        db.executemany("update visits set ranking=? where id=?", updates)
        for key, data, aliases in histories:
            event = db.execute(
                "insert into history(field,anchor,events) values(?,?,?)", (i, key, data)
            ).lastrowid
            db.executemany(
                "insert into aliases values(?,?)", ((name, event) for name in aliases)
            )
        # The longer observing ledger outlives the rolling peer bank.
        cutoff = db.execute(
            "select id from history order by id desc limit 1 offset 150000"
        ).fetchone()
        if cutoff:
            db.execute("delete from aliases where event<=?", cutoff)
            db.execute("delete from history where id<=?", cutoff)
        db.execute(
            "update visits set records=null,ranking=null where records is not null and id not in (select id from visits where records is not null order by id desc limit 96)"
        )
        while store.used(db) > store.LIMITS[NAME] * 0.90:
            oldest = db.execute(
                "select min(id) from visits where records is not null"
            ).fetchone()[0]
            if oldest is None:
                first = db.execute("select min(field) from history").fetchone()[0]
                if first is None:
                    raise ValueError("Protected study inputs reached storage guard")
                db.execute(
                    "delete from aliases where event in (select id from history where field=?)",
                    (first,),
                )
                db.execute("delete from history where field=?", (first,))
                continue
            db.execute(
                "update visits set records=null,ranking=null where id=?", (oldest,)
            )
    print("Field", i, role, flush=True)


def finish(db, doc):
    fields = [
        json.loads(s)
        for (s,) in db.execute(
            "select info from visits where original is not null order by id"
        )
    ]
    ids = {f["hash"]: f["id"] for f in fields}

    def read(h):
        return zlib.decompress(
            db.execute("select original from visits where id=?", (ids[h],)).fetchone()[
                0
            ]
        )

    result = model.replay(dict(doc, fields=fields), read)
    with db:
        db.execute(
            "insert into final values(1,?)",
            (
                json.dumps(
                    dict(result=result, result_hash=model.digest(result), fields=fields)
                ),
            ),
        )


def status(db, doc, state):
    totals, phase = counts(db)
    result = db.execute("select result from final").fetchone()
    store.status(
        NAME,
        state,
        version=doc["version"],
        start=utc(doc["start"]),
        cutoff=doc["cutoff"],
        phase=phase,
        counts=totals,
        goals={k: P[k] for k in PHASES},
        used=store.used(db),
        histories=db.execute("select count(*) from history").fetchone()[0],
        promoted=False,
        final=json.loads(result[0])["result"] if result else None,
    )


def run():
    lock = store.lock(NAME)
    with (
        closing(store.database(NAME)) as db,
        closing(store.read(store.path("wavelengths"))) as source,
    ):
        try:
            doc = init(db, source)
            while lock:
                if not store.writable():
                    status(db, doc, "Storage pause")
                    time.sleep(90)
                    continue
                if (
                    counts(db)[1] == "complete"
                    and not db.execute("select 1 from final").fetchone()
                ):
                    status(db, doc, "Replaying locked study")
                    finish(db, doc)
                last = db.execute("select coalesce(max(id),0) from visits").fetchone()[
                    0
                ]
                item = source.execute(
                    "select id,closed from fields where id>? order by id limit 1",
                    (last,),
                ).fetchone()
                if not item or item[1] is None:
                    status(db, doc, "Waiting for fields")
                    time.sleep(30)
                else:
                    step(db, source, doc, item[0])
                    status(db, doc, "Screening")
        except (ValueError, KeyError, OSError) as e:
            store.status(NAME, "Integrity hold", promoted=False, error=type(e).__name__)
            raise


if __name__ == "__main__":
    run()
