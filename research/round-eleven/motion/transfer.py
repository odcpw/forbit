"""A fixed three-night forecast on new PS1 fields and an anonymous recount."""

import argparse
import json
import os
import shutil
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fields

# isort: split
import study as s

a = fields.a
N = 32


def require(ok, why):
    if not ok:
        raise ValueError(why)


def emit(value):
    print(json.dumps(value, allow_nan=False, separators=(",", ":"), sort_keys=True))


def digest(value):
    return a.sha(json.dumps(value, sort_keys=True, allow_nan=False).encode())


def sources():
    # Include only project sources actually loaded by the collector and scorer.
    loaded = {
        Path(m.__file__).resolve()
        for m in tuple(sys.modules.values())
        if getattr(m, "__file__", None)
    }
    loaded.add(HERE / "Protocol.md")
    return {
        str(p.relative_to(a.RESEARCH)): a.sha(p.read_bytes())
        for p in loaded
        if p.is_relative_to(a.RESEARCH)
    }


def prepare(root, freeze):
    specs, records, log = fields.gather(root)
    plan = s.choose_sites(root, specs, records)
    path = root / "cells.json"
    if freeze and not path.exists():
        a.save(path, plan)
    require(plan == a.read(path), "changed coverage")
    loss = Counter()
    for *_, reasons in log:
        loss.update(reasons)
    requests = [row for _, _, _, rows, _ in log for row in rows]
    lock = {
        "source": sources(),
        "inputs": {
            k: a.sha((root / k).read_bytes())
            for k in (
                "seed",
                "exclusions.json",
                "selection.json",
                "receipts.json",
                "cells.json",
            )
        },
        "positions": fields.COUNT,
        "selected": len(a.read(root / "selection.json")["groups"]),
        "attempted": len({i for i, *_ in log}),
        "crops": sum(j == 0 for _, _, j, _, _ in log),
        "requested": len(requests),
        "received": sum(bool(r) for r in requests),
        "bytes": sum(r["bytes"] for r in requests if r),
        "rejected_images": loss,
        "fields_with_three_triplets": len(specs),
        "status": plan["status"],
        "draws_per_field": N,
    }
    packet = []
    key = (root / "seed").read_bytes()
    for i, (field, record, site) in enumerate(
        zip(specs, records, plan["assignments"], strict=True)
    ):
        if site is not None:
            seed = a.sha(key + f"/draw/{i}".encode())
            packet.append([field, record, site["cells"][2], seed])
    lock["packet"] = digest(packet)
    return lock, packet


def experiment(field, visits, loc, seed):
    ctx, later = s.timing(visits[:2], visits[2], field["center"])
    bank = s.grid_state(ctx)
    search = s.training(bank, s.tracks(ctx, *bank), loc, visits[:2], Counter())
    plant = s.sample(seed, loc, N)
    alternate = s.swap(ctx, plant)
    early = s.tracks(ctx, *plant, truth=True)
    late = s.tracks(later, *plant, truth=True)
    cross = early.copy()
    cross[:, 3:] = s.tracks(ctx, *alternate, truth=True)[:, 3:]
    displaced = s.tracks(later, *alternate, truth=True)
    forecasts = []
    for group, n, t, u, peak in (
        ("blank", 1, [None], [None], 8),
        ("bright", N, early, late, 8),
        ("faint", N, early, late, 5),
        ("impostor", N, cross, displaced, 8),
    ):
        for j in range(n):
            fit = s.forecast(search, ctx, later, visits[:2], t[j], peak)
            forecasts.append((group, t[j], u[j], peak, fit))
            if group == "bright":
                forecasts.append(("lost", t[j], None, peak, fit))

    votes = {k: [] for k in s.GROUPS}
    for group, t, u, peak, fit in forecasts:
        positive = group in ("bright", "faint")
        stats, outcome, _ = s.score(visits, later, t, u, peak, fit, positive)
        codes = []
        for arm, vote in zip(s.ARMS, outcome, strict=True):
            if vote is None:
                codes.append("-")
            elif not vote:
                codes.append("r")
            elif not positive:
                codes.append("a")
            elif not stats["covered"]:
                codes.append("u")
            else:
                codes.append("y" if stats[arm + "_recovered"] else "w")
        votes[group].append(
            [
                stats["covered"],
                stats["alerts"],
                "".join(codes),
                stats["inside_90"] if stats["radius_trials"] else None,
            ]
        )
    return votes


def check(votes):
    require(set(votes) == set(s.GROUPS), "missing scene")
    for group, rows in votes.items():
        require(len(rows) == (1 if group == "blank" else N), "incomplete scene")
        positive = group in ("bright", "faint")
        for covered, alert, codes, inside in rows:
            require(covered in (0, 1) and alert in (0, 1), "invalid status")
            allowed = "yw" if covered else "u"
            require(
                len(codes) == 3
                and set(codes) <= set("-r" + (allowed if positive else "a")),
                "bad vote",
            )
            require(alert or codes == "---", "unearned vote")
            if positive and covered and codes[2] != "-":
                require(inside in (0, 1), "missing uncertainty check")
            else:
                require(inside is None, "unearned uncertainty check")
    for b, f, l in zip(votes["bright"], votes["faint"], votes["lost"], strict=True):
        require(b[0] == f[0] and b[1] == l[1], "unpaired injections")
        require(
            [x == "-" for x in b[2]] == [x == "-" for x in l[2]],
            "changed held-out masks",
        )


def recount(rows, lock):
    require(lock["source"] == sources(), "changed code")
    require(
        lock["draws_per_field"] == N
        and lock["status"].get("complete_schedule", 0) == len(rows),
        "changed sample",
    )
    require(len(rows) > 0, "no usable fields")
    totals = {g: Counter() for g in s.GROUPS}
    details = []
    for votes in rows:
        check(votes)
        field = {}
        for group, c in totals.items():
            records = votes[group]
            c["trials"] += len(records)
            c["covered"] += sum(r[0] for r in records)
            c["nominated"] += sum(r[1] for r in records)
            for _, _, codes, inside in records:
                if inside is not None:
                    c["uncertainty_trials"] += 1
                    c["inside_90"] += inside
                for arm, code in zip(s.ARMS, codes, strict=True):
                    c[arm + "_tested"] += int(code != "-")
                    c[arm + "_accepted"] += int(code in "awyu")
                    if group in ("bright", "faint"):
                        c[arm + "_recovered"] += int(code == "y")
                        c[arm + "_misplaced"] += int(code == "w")
                        c[arm + "_unsupported"] += int(code == "u")
            if group in ("bright", "faint"):
                wins = [[r[2][j] == "y" for r in records] for j in range(3)]
                field[group] = list(map(sum, wins))
                for arm, base in zip(s.ARMS[:2], wins[:2], strict=True):
                    index = s.ARMS.index(arm)
                    for rec, x, y in zip(records, base, wins[2], strict=True):
                        c["gain_over_" + arm] += int(y and not x)
                        c["loss_to_" + arm] += int(x and not y)
                        # A distribution may have valid pixels while its mean is masked.
                        if rec[0] and rec[2][index] != "-" and rec[2][2] != "-":
                            c["common_with_" + arm] += 1
                            c["common_gain_over_" + arm] += int(y and not x)
                            c["common_loss_to_" + arm] += int(x and not y)
        # Bound clean recovery without imputing a rejection on an untested control.
        for bright, crossing, lost in zip(
            votes["bright"], votes["impostor"], votes["lost"], strict=True
        ):
            for j, arm in enumerate(s.ARMS):
                controls = (crossing[2][j], lost[2][j])
                hit = bright[2][j] == "y"
                totals["bright"][arm + "_clean_lower"] += int(
                    hit and controls == ("r", "r")
                )
                totals["bright"][arm + "_clean_upper"] += int(
                    hit and "a" not in controls
                )
        details.append(field)
    omission = {}
    for g in ("bright", "faint"):
        diffs = [x[g][2] - x[g][0] for x in details]
        if len(diffs) > 1:
            omission[g] = [sum(diffs) - max(diffs), sum(diffs) - min(diffs)]
    bright = totals["bright"]
    return {
        "clean_difference_bounds": [
            bright["marginal_clean_lower"] - bright["grid_clean_upper"],
            bright["marginal_clean_upper"] - bright["grid_clean_lower"],
        ],
        "inputs": digest(lock),
        "votes": digest(rows),
        "fields": details,
        "totals": totals,
        "omit_one_field_net_vs_grid": omission,
        "production_eligible": False,
    }


def images(root, packet):
    for _, record, _, _ in packet:
        for row in record:
            if row is None:
                continue
            path = root / row["file"]
            require(path.parent == root and not path.is_symlink(), "unsafe packet path")
            require(a.sha(path.read_bytes()) == row["sha256"], "changed image")
            yield path


def run(root, freeze, pack, compact):
    if compact:
        require(not freeze and not pack, "packet is for replay only")
        packet = a.read(root / "packet.json")
        lock = a.read(HERE / "lock.json")
        require(digest(packet) == lock["packet"], "changed packet")
        for _ in images(root, packet):
            pass
    else:
        lock, packet = prepare(root, freeze)
    if pack:
        require(
            freeze and not pack.resolve().is_relative_to(a.RESEARCH.parent),
            "private package only during freeze",
        )
        pack.mkdir(mode=0o700)
        for path in images(root, packet):
            shutil.copyfile(path, pack / path.name)
        a.save(pack / "packet.json", packet)
    if freeze:
        emit(lock)
        return
    require(
        lock == a.read(HERE / "lock.json") and lock["source"] == sources(),
        "different reserve",
    )
    rows = []
    for field, record, cell, seed in packet:
        visits = [s.visit(field, k, root, record, Counter()) for k in range(3)]
        require(all(visits), "lost assigned field")
        rows.append(experiment(field, visits, s.SITES[cell], int(seed, 16)))
        print("Scored field", len(rows), file=sys.stderr, flush=True)
    recount(rows, lock)
    emit(rows)


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path, nargs="?")
    parser.add_argument("--freeze", action="store_true")
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--pack", type=Path)
    parser.add_argument("--compact", action="store_true")
    args = parser.parse_args()
    if args.root:
        run(args.root.resolve(), args.freeze, args.pack, args.compact)
    else:
        result = recount(a.read(HERE / "votes.json"), a.read(HERE / "lock.json"))
        if args.report:
            print(json.dumps(result, indent=2, sort_keys=True))
        else:
            require(result == a.read(HERE / "report.json"), "recount mismatch")
            print(
                "Verified fixed sources and all votes on",
                len(result["fields"]),
                "fields.",
            )
