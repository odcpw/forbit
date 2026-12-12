"""Bounded Kepler download queue. Only fully checked, atomic files are visible."""

import fcntl
import hashlib
import os
import shutil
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


def produce():
    import screen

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
    with ThreadPoolExecutor(screen.PARALLEL) as pool:
        while True:
            items = inventory()
            size = sum(i.size for i in items)
            free = shutil.disk_usage(ROOT).free
            blocked = free < 120 * 2**30
            exhausted = False
            excluded = {i.kic for i in items} | {j[0] for j in inflight.values()}
            # Reserve room for every outstanding response at its maximum length.
            while (
                not blocked
                and len(inflight) < parallel
                and size + (len(inflight) + 1) * RANGE_BYTES <= CAPACITY
                and time.time() >= cooldown
            ):
                job = programs.pick(c, excluded)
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
                    done += 1
                    healthy += 1
                    if (
                        healthy >= 4
                        and parallel < screen.PARALLEL
                        and time.time() >= cooldown
                    ):
                        parallel += 1
                        healthy = 0
                except Exception as exc:
                    traceback.print_exc()
                    (DIRECTORY / (k + ".part")).unlink(missing_ok=True)
                    healthy = 0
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
    produce()
