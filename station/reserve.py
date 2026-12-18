"""Bounded Kepler download queue. Only fully checked, atomic files are visible."""

import fcntl
import hashlib
import os
import time
import traceback
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from dataclasses import dataclass
from pathlib import Path
from common import DATA, ROOT, connect, utc, write_json
import programs

DIRECTORY = DATA / "prefetch"
CAPACITY = 1_550_000_000
TARGET = 1_100_000_000
# Upper bound on the stitched FITS range, excluding quarter HDUs.
RANGE_BYTES = 5_100_480


def releasing(items, source, now):
    return bool(items and (now - items[-1].arrived > 60 or source.get("exhausted")))


def filling(size):
    # Allow one file of fluctuation while the rolling reserve is in use.
    return size < TARGET - RANGE_BYTES


@dataclass(frozen=True)
class Item:
    path: Path
    kic: str
    arrived: float
    elapsed: float
    digest: str
    size: int

    def read(self):
        raw = self.path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != self.digest:
            raise ValueError("Buffered light curve changed")
        return raw


def inventory():
    items = []
    for path in sorted(DIRECTORY.glob("*.fits")):
        try:
            stamp, k, micros, digest = path.stem.split("-")
            items.append(
                Item(
                    path,
                    k,
                    int(stamp) / 1e9,
                    int(micros) / 1e6,
                    digest,
                    path.stat().st_size,
                )
            )
        except FileNotFoundError:
            continue  # consumption raced this snapshot
    return items


def publish(k, data, elapsed):
    digest = hashlib.sha256(data).hexdigest()
    temporary = DIRECTORY / (k + ".part")
    with temporary.open("wb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    temporary.replace(
        DIRECTORY / f"{time.time_ns()}-{k}-{round(elapsed * 1e6)}-{digest}.fits"
    )


def retry(c, k, attempts, exc):
    with c:
        c.execute(
            """UPDATE jobs SET error=?,attempts=attempts+1,due=?,rank=rank-0.2
            WHERE key=? AND lane='kepler' AND finished IS NULL""",
            (str(exc)[:280], time.time() + min(86400, 240 * 2 ** min(attempts, 9)), k),
        )


TRIAL = DATA / "download-trial.json"
REQUEST = DATA / "download-trial.request"


class DownloadTrial:
    """One opt-in crossover using normal survey assignments, never duplicate reads."""
    order = (8, 10, 12, 12, 10, 8)

    def __init__(self, default):
        self.default = default
        self.limit = default
        self.live = REQUEST.exists()
        self.start = None
        self.pending = []
        self.windows = []
        if self.live:
            REQUEST.unlink()
            self.limit = self.order[0]
            self.save("warming")
        elif TRIAL.exists():
            import json
            old = json.loads(TRIAL.read_text())
            # A restart invalidates an interrupted measurement.
            if old["state"] in ("warming", "measuring"):
                write_json(TRIAL, dict(old, state="interrupted"))
            elif old["state"] == "validated":
                self.limit = old["accepted"] if old["accepted"] in self.order else default
            elif old["state"] == "awaiting screens":
                self.windows = old["windows"]

    def save(self, state):
        write_json(TRIAL, dict(state=state, stamp=utc(), windows=self.windows,
                               limit=self.limit, accepted=self.default if self.live else self.limit))

    def abort(self):
        if self.live or self.limit > self.default or self.windows:
            self.live = False
            self.limit = self.default
            self.save("stopped on error")
            self.windows = []

    def observe(self, k, elapsed, parallel, c):
        if not self.live:
            if self.windows and time.monotonic() >= getattr(self, "next_check", 0):
                self.next_check = time.monotonic() + 60
                self.validate(c)
            return
        if parallel != self.limit:
            return
        now = time.monotonic()
        if self.start is None:
            self.start = now
            self.pending = []
            self.warm = True
        if self.warm:
            # Flush old requests and allow the new connections to reach steady state.
            if now - self.start >= 35 and elapsed <= now - self.start:
                self.start = now
                self.warm = False
                self.save("measuring")
            return
        if elapsed > now - self.start + 35:
            self.abort()
            return
        self.pending.append((k, elapsed))
        duration = now - self.start
        if len(self.pending) < 20 or duration < 75:
            return
        self.windows.append(dict(slots=self.limit, seconds=duration, end=utc(),
                                 samples=self.pending))
        self.start = None
        self.live = len(self.windows) < len(self.order)
        self.limit = self.order[len(self.windows)] if self.live else self.default
        self.save("warming" if self.live else "awaiting screens")

    def validate(self, c):
        # Only genuine completed searches count. Wait out the full rolling buffer.
        rates = {s: [] for s in self.order}
        tails = {s: [] for s in self.order}
        for window in self.windows:
            samples = window["samples"]
            records = [c.execute("select trials from screens where kic=?", (k,)).fetchone()
                       for k, _ in samples]
            if not all(records):
                return
            usable = sum(r[0] > 0 for r in records)
            window["usable_per_hour"] = 3600 * usable / window["seconds"]
            rates[window["slots"]].append(window["usable_per_hour"])
            latency = sorted(t for _, t in samples)
            tails[window["slots"]].append(latency[int(.95 * (len(latency)-1))])
        # Require repeatable gains in both directions and bounded tail latency.
        for size in (10, 12):
            if (all(x > 1.10*y for x, y in zip(rates[size], rates[8]))
                    and max(tails[size]) <= 1.30*max(tails[8])
                    and sum(rates[size]) > 1.05*sum(rates[self.limit])):
                self.limit = size
        self.save("validated")
        self.windows = []


def produce():
    import screen
    import transfer
    from archive_space import archive_has_room

    DIRECTORY.mkdir(mode=0o700, exist_ok=True)
    lock = (DATA / "prefetch.lock").open("w")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    c = connect()
    for path in DIRECTORY.glob("*.part"):
        path.unlink()
    since = utc()
    inflight = {}
    parallel = 4
    healthy = done = 0
    cooldown = 0
    trial = DownloadTrial(screen.PARALLEL)
    delivery = transfer.Delivery()
    with ThreadPoolExecutor(max(trial.order)) as pool:
        while True:
            parallel = min(parallel, trial.limit)
            items = inventory()
            size = sum(i.size for i in items)
            blocked = not archive_has_room(ROOT, bulk=True)
            exhausted = False
            excluded = {i.kic for i in items} | {j[0] for j in inflight.values()}
            # Reserve room for every outstanding response at its maximum length.
            while (
                not blocked
                and len(inflight) < parallel
                and size + (len(inflight) + 1) * RANGE_BYTES <= CAPACITY
                and time.time() >= cooldown
            ):
                job = delivery.pick(c, excluded) or programs.pick(c, excluded)
                if not job:
                    exhausted = True
                    break
                excluded.add(job[0])
                inflight[pool.submit(screen.fetch, job[0])] = job
            state = (
                "Storage pause"
                if blocked
                else "Cooling down"
                if time.time() < cooldown
                else "Downloading"
                if inflight
                else "Waiting"
                if exhausted
                else "Full"
            )
            write_json(
                DATA / "prefetch.json",
                dict(
                    utc=utc(),
                    since=since,
                    state=state,
                    done=done,
                    bytes=size,
                    files=len(items),
                    target=TARGET,
                    capacity=CAPACITY,
                    active=len(inflight),
                    parallel=parallel,
                    exhausted=exhausted and not inflight,
                ),
            )
            if not inflight:
                time.sleep(3)
                continue
            ready, _ = wait(inflight, timeout=3, return_when=FIRST_COMPLETED)
            for future in ready:
                k, attempts = inflight.pop(future)
                try:
                    raw, elapsed = future.result()
                    # Confirm the KIC, HDU checksums, and data bounds before publishing.
                    _, _, _, n = screen.unpack(k, raw)
                    publish(k, raw[:n], elapsed)
                    delivery.retain(k, raw[:n])
                    done += 1
                    trial.observe(k, elapsed, parallel, c)
                    healthy += 1
                    if (
                        healthy >= 4
                        and parallel < trial.limit
                        and time.time() >= cooldown
                    ):
                        parallel += 1
                        healthy = 0
                except Exception as exc:
                    traceback.print_exc()
                    (DIRECTORY / (k + ".part")).unlink(missing_ok=True)
                    healthy = 0
                    trial.abort()
                    if getattr(exc, "code", 0) in (429, 503):
                        parallel = max(1, parallel // 2)
                        delay = exc.headers.get("Retry-After", "")
                        cooldown = max(
                            cooldown,
                            time.time()
                            + max(90, int(delay) if delay.isdigit() else 90),
                        )
                    elif isinstance(exc, OSError):
                        parallel = max(1, parallel - 1)
                    retry(c, k, attempts, exc)


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["trial"]:
        REQUEST.touch(exist_ok=False)
        print("Restart forbit-buffer to start a single measured sweep.")
    else:
        produce()
