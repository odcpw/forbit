"""Archive one completed fOrbit research reserve. Copy, verify, then opt in to retirement."""

import argparse
import fcntl
import hashlib
import json
import os
import re
import stat
import subprocess
import sys
import tempfile
import time
from pathlib import Path

RESERVES = ".local/share/forbit/study-reserves"
SSH = ["ssh", "-oBatchMode=yes", "-oStrictHostKeyChecking=yes"]
IDLE = 6 * 3600


def require(ok, why):
    if not ok:
        raise RuntimeError(why)


def validate(host, name):
    require(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", host), "Use an SSH alias")
    require(
        re.fullmatch(r"round-[a-z]+(?:-[a-z]+)*-[a-f0-9]{12}", name),
        "Expected one completed round's exact name",
    )


def private(folder):
    s = folder.lstat()
    require(
        folder.resolve() == folder.absolute()
        and stat.S_ISDIR(s.st_mode)
        and s.st_uid == os.getuid()
        and s.st_mode & 0o077 == 0,
        "Use an owned private directory without symlinks",
    )


def exclusive(folder):
    # A directory lock serializes our own processes. Other tools need not honor it.
    fd = os.open(folder, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    return fd


def idle(folder):
    # Holding the directory open gives lsof a positive control. -Q lets the
    # other entries be unused. A failed command or an empty answer is unsafe.
    p = subprocess.run(
        ["lsof", "-nP", "-Q", "-Fp", "+D", str(folder)],
        check=True,
        capture_output=True,
        timeout=60,
    )
    require(
        not p.stderr and p.stdout.splitlines() == [f"p{os.getpid()}".encode()],
        "Open handle or incomplete lsof scan",
    )


def fingerprint(s):
    return s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_mode, s.st_nlink


def fail(error):
    # os.fwalk silently omits unreadable directories by default.
    raise error


def inventory(root, host, name, *, station=False):
    """Return canonical content and a private inode guard for final unlink."""
    private(root)
    device = root.parent.stat().st_dev
    entries, seen, counts, files, dirs = {}, {}, {}, {}, []
    cutoff = time.time() - IDLE
    for base, subdirs, names, fd in os.fwalk(root, onerror=fail):
        subdirs.sort()
        for entry in [".", *sorted(names)]:
            path = Path(base) / entry
            rel = str(path.relative_to(root))
            s = os.stat(entry, dir_fd=fd, follow_symlinks=False)
            require(
                s.st_dev == device
                and s.st_uid == os.getuid()
                and (not station or s.st_mtime < cutoff),
                f"Foreign, mounted or recent entry: {rel}",
            )
            meta = [stat.S_IMODE(s.st_mode), s.st_mtime_ns]
            if entry == ".":
                dirs.append(rel)
                entries[rel] = ["dir", *meta]
                continue
            require(stat.S_ISREG(s.st_mode), f"Non-regular file: {rel}")
            files[rel] = fingerprint(s)
            key = (s.st_dev, s.st_ino)
            counts[key] = counts.get(key, 0) + 1
            if key not in seen:
                raw = os.open(entry, os.O_RDONLY | os.O_NOFOLLOW, dir_fd=fd)
                with os.fdopen(raw, "rb") as f:
                    digest = hashlib.file_digest(f, "sha256").hexdigest()
                    require(fingerprint(os.fstat(raw)) == files[rel], "File changed")
                seen[key] = rel, s.st_nlink
                entries[rel] = ["file", *meta, s.st_size, digest]
            else:
                entries[rel] = ["link", seen[key][0]]
        # fwalk skips symlinked directories on descent.
        for d in subdirs:
            s = os.stat(d, dir_fd=fd, follow_symlinks=False)
            require(stat.S_ISDIR(s.st_mode) and s.st_dev == device, "Unsafe directory")
        if not station:
            os.fsync(fd)
    require(
        files and all(counts[k] == v[1] for k, v in seen.items()),
        "Empty reserve or hard links outside the reserve",
    )
    doc = {"format": 1, "host": host, "reserve": name, "entries": entries}
    return (json.dumps(doc, sort_keys=True) + "\n").encode(), files, dirs


def sha(data):
    return hashlib.sha256(data).hexdigest()


def receipt(path, data):
    with path.open("xb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())


def station(host, name, token=None):
    validate(host, name)
    base = Path.home() / RESERVES
    private(base)
    folder = base / name
    lock = exclusive(folder)
    try:
        idle(folder)
        data, _, _ = inventory(folder, host, name, station=True)
        if token is None:
            sys.stdout.buffer.write(data)
            return
        require(sha(data) == token, "Station data differ from verified copy")
        # Detach the original path before the final open-file and byte checks.
        stage = base / (".retiring-" + token)
        pending = base / (".pending-" + token)
        done = base / ("offloaded-" + token + ".json")
        require(
            not any(os.path.lexists(p) for p in [stage, pending, done]),
            "Check previous retirement state first",
        )
        os.rename(folder, stage)
        try:
            check, files, dirs = inventory(stage, host, name, station=True)
            require(data == check, "Changed during retirement")
            idle(stage)
            receipt(pending, data)
        except BaseException:
            if not os.path.lexists(folder):
                os.rename(stage, folder)
            raise
        # No recursive delete. A new file, replaced inode or new hardlink
        # stops retirement, leaving the private archive and recovery markers.
        for rel, expected in files.items():
            path = stage / rel
            require(fingerprint(path.lstat()) == expected, "Changed inode")
        for rel, expected in files.items():
            path = stage / rel
            require(fingerprint(path.lstat())[:-1] == expected[:-1], "Changed file")
            path.unlink()
        for rel in reversed(dirs):
            (stage / rel).rmdir()
        os.rename(pending, done)
        print("Retired", name, token)
    finally:
        os.close(lock)


def remote(host, name, *args):
    return subprocess.check_output(
        [*SSH, host, "python3", "-BI", "-", host, name, *args],
        input=Path(__file__).read_bytes(),
    )


def run(a):
    store, host, name = a.store, a.host, a.name
    validate(host, name)
    if a.command == "copy":
        store.mkdir(mode=0o700, exist_ok=True)
    private(store)
    lock = exclusive(store)
    folder = store / name
    record = store / (name + ".json")
    try:
        if a.command == "copy":
            require(
                not os.path.lexists(record) and not os.path.lexists(folder),
                "Refusing to overwrite an archive",
            )
            extra = []
            if a.basis:
                basis = a.basis.resolve(strict=True)
                require(
                    basis.is_dir() and not store.resolve().is_relative_to(basis),
                    "Use a separate local basis directory",
                )
                # Reuse same-path matching payload locally, never hard-link to
                # the working data. The SHA-256 comparison remains mandatory.
                extra = ["--checksum", "--no-inc-recursive", f"--copy-dest={basis}"]
            data = remote(host, name)
            stage = Path(tempfile.mkdtemp(dir=store, prefix=".copy-"))
            subprocess.run(
                [
                    "rsync",
                    "-rHpt",
                    "--fsync",
                    *extra,
                    "-e",
                    " ".join(SSH),
                    "--",
                    f"{host}:{RESERVES}/{name}/",
                    str(stage) + "/",
                ],
                check=True,
            )
            require(
                data == inventory(stage, host, name)[0] == remote(host, name),
                "Transfer mismatch or changed source",
            )
            os.rename(stage, folder)
            receipt(record, data)
            os.fsync(lock)
        else:
            require(stat.S_ISREG(record.lstat().st_mode), "Invalid receipt")
            data = record.read_bytes()
            require(data == inventory(folder, host, name)[0], "Local archive mismatch")
        entries = json.loads(data)["entries"].values()
        print(
            "Verified",
            name,
            sum(v[0] != "dir" for v in entries),
            "paths,",
            sum(v[3] for v in entries if v[0] == "file"),
            "unique bytes, SHA256",
            sha(data),
            flush=True,
        )
        if a.command == "retire":
            require(a.sha256 == sha(data), "Supply the verified manifest digest")
            print(remote(host, name, sha(data)).decode().strip())
    finally:
        os.close(lock)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", required=True)
    parser.add_argument("--store", required=True, type=Path)
    commands = parser.add_subparsers(dest="command", required=True)
    for command in ("copy", "verify", "retire"):
        sub = commands.add_parser(command)
        sub.add_argument("name")
        if command == "copy":
            sub.add_argument(
                "--basis",
                type=Path,
                help="Reuse matching local files from this directory",
            )
        if command == "retire":
            sub.add_argument("--sha256", required=True)
    run(parser.parse_args())


if __name__ == "__main__":
    os.umask(0o077)
    if __file__ == "<stdin>":
        station(*sys.argv[1:])
    else:
        main()
