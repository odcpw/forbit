"""Private, append-only local event summaries across TESS visits."""

import argparse
import hashlib
import io
import json
import os
import sqlite3
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from orbit import OFFSETS, D, events, fit, interval, require


def private(path):
    require(
        not path.resolve().is_relative_to(HERE.parents[2]),
        "keep private data outside the checkout",
    )


def open_db(path, create=False):
    private(path)
    if create:
        path.touch(mode=0o600, exist_ok=False)
    db = sqlite3.connect(f"{path.resolve().as_uri()}?mode=rw", uri=True)
    db.execute("PRAGMA foreign_keys=ON")
    revision = hashlib.sha256(
        (HERE / "orbit.py").read_bytes() + Path(__file__).read_bytes()
    ).hexdigest()
    if create:
        db.executescript("""
            CREATE TABLE method(hash TEXT PRIMARY KEY);
            CREATE TABLE proposal(tag TEXT PRIMARY KEY, clocks TEXT NOT NULL);
            CREATE TABLE visit(tag TEXT REFERENCES proposal, seq INTEGER,
                hash TEXT UNIQUE, start REAL, stop REAL, PRIMARY KEY(tag,seq));
            CREATE TABLE timing(tag TEXT, seq INTEGER, slot INTEGER, cycle INTEGER,
                offset REAL, variance REAL, evidence REAL, PRIMARY KEY(tag,slot,cycle),
                FOREIGN KEY(tag,seq) REFERENCES visit(tag,seq));
        """)
        with db:
            db.execute("INSERT INTO method VALUES (?)", (revision,))
    require(
        db.execute("SELECT hash FROM method").fetchall() == [(revision,)],
        "different ledger model",
    )
    return db


def append(db, tag, path, clocks=None, expected=None):
    """Call within a transaction. Visit ordering, repeated files and event cycles are checked."""
    data = path.read_bytes()
    checksum = hashlib.sha256(data).hexdigest()
    require(expected is None or checksum == expected, "unexpected observation")
    with np.load(io.BytesIO(data), allow_pickle=False) as sample:
        t = np.asarray(sample["t"], float)
        y = np.asarray(sample["y"], float)
    require(
        t.ndim == 1
        and len(t) > 0
        and t.shape == y.shape
        and np.isfinite(t + y).all()
        and np.all(np.diff(t) > 0.99 * D),
        "invalid samples",
    )
    if clocks is not None:
        pair = np.asarray(clocks, float)
        require(
            pair.shape == (2, 3)
            and np.isfinite(pair).all()
            and np.all(pair[:, 0] > 2 * pair[:, 2])
            and np.all(pair[:, 2] >= D),
            "invalid proposal",
        )
        db.execute(
            "INSERT INTO proposal VALUES (?,?)", (tag, json.dumps(pair.tolist()))
        )
        seq = 1
    else:
        prev = db.execute(
            """SELECT clocks, seq, stop FROM proposal JOIN visit USING(tag)
                          WHERE tag=? ORDER BY seq DESC LIMIT 1""",
            (tag,),
        ).fetchone()
        require(
            prev is not None and t[0] - prev[2] > 0.99 * D,
            "unknown proposal or overlapping visit",
        )
        clocks = json.loads(prev[0])
        seq = prev[1] + 1
    db.execute(
        "INSERT INTO visit VALUES (?,?,?,?,?)", (tag, seq, checksum, t[0], t[-1])
    )
    # Freeze both predictions before using any flux from the incoming visit.
    states = [fit(visits(db, tag, i, 1, seq - 1)) for i in (0, 1)]
    predicted = np.array(clocks, float)
    for i, state in enumerate(states):
        if state is not None:
            predicted[i, :2] += D * state[0][::-1]
    for i in (0, 1):
        db.executemany(
            "INSERT INTO timing VALUES (?,?,?,?,?,?,?)",
            (
                (tag, seq, i, *row)
                for row in events(t, y, predicted[i], predicted[1 - i], states[i])
            ),
        )


def visits(db, tag, slot, first, last):
    return db.execute(
        """SELECT cycle, offset, variance, evidence FROM timing
                WHERE tag=? AND slot=? AND seq BETWEEN ? AND ? ORDER BY cycle""",
        (tag, slot, first, last),
    ).fetchall()


def predict(db, tag, day, through=None):
    """Closest conjunction to a requested relative day, using visits through a given index."""
    row = db.execute(
        """SELECT clocks, count(*) FROM proposal JOIN visit USING(tag)
                      WHERE tag=? GROUP BY tag""",
        (tag,),
    ).fetchone()
    require(row is not None and np.isfinite(day), "unknown proposal or day")
    through = row[1] if through is None else through
    require(1 <= through <= row[1], "unknown visit")
    for i, (p, h, _) in enumerate(json.loads(row[0])):
        timing = visits(db, tag, i, 1, through)
        state = fit(timing)
        output = {"visit": through, "slot": i, "events": len(timing)}
        if state is not None:
            delta, width = interval(state)
            period = p + delta
            epoch = h + interval(state, 0)[0]
            cycle = round((day - epoch) / period)
            shift, radius = interval(state, cycle)
            output.update(
                period=period,
                epoch=epoch,
                in_window=bool(radius <= D * max(OFFSETS)),
                period_radius90=width,
                cycle=cycle,
                center=h + cycle * p + shift,
                time_radius90=radius,
            )
        yield output


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("db", type=Path)
    parser.add_argument("tag")
    parser.add_argument("day", type=float)
    parser.add_argument("--visit", type=Path)
    parser.add_argument(
        "--clocks",
        type=json.loads,
        help="Two [period,epoch,duration] rows, once per object",
    )
    parser.add_argument(
        "--through", type=int, help="Replay through this visit (one-based)"
    )
    args = parser.parse_args()
    require(args.visit or args.clocks is None, "initial clocks require a visit")
    db = open_db(args.db, create=args.clocks is not None and not args.db.exists())
    with db:
        if args.visit:
            append(db, args.tag, args.visit, args.clocks)
        print(json.dumps(list(predict(db, args.tag, args.day, args.through)), indent=2))
