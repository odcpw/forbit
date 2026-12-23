"""Two held-out experiments. Freeze the seed, then both forecasts, before scoring."""

import json, sys, secrets
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from inputs import OUT, save, digest, require
import eccentric as e
import moving as m


def verified(name, where=OUT):
    locks = dict(
        (tag, h)
        for h, tag in (
            l.split() for l in (HERE / "seals.sha256").read_text().splitlines()
        )
    )
    raw = (where / (name + ".json")).read_bytes()
    require(digest(raw) == locks[name], "unsealed " + name)
    return json.loads(raw, object_pairs_hook=e.c.base.distinct)


def predict(seed):
    stars, sky = verified("stars"), verified("sky")
    require(
        len(stars) == len(set(stars)) == e.N
        and len(set(h for h, k in sky)) == len(sky) == m.N,
        "field count",
    )
    e.check()
    jobs = [
        (seed, i, key, cell)
        for i, (key, cell) in enumerate(zip(stars, e.plan(seed), strict=True))
    ]
    if not (OUT / "binary.json").exists():
        with ProcessPoolExecutor(3) as pool:
            save(OUT / "binary.json", list(pool.map(e.predict, jobs)))
    else:
        print("binary", digest((OUT / "binary.json").read_bytes()))
    save(OUT / "motion.json", [m.predict(seed, i, j) for i, j in enumerate(sky)])


def paired(a, b):
    x = np.subtract(b, a, dtype=int)
    wins = int(sum(x > 0))
    losses = int(sum(x < 0))
    p = float(binom.sf(wins - 1, wins + losses, 0.5)) if wins else 1.0
    return dict(wins=wins, losses=losses, p=p)


def binary(seed, rows, scene):
    require(len(rows) == e.N, "fields")
    counts = [Counter() for _ in range(2)]
    flags = [[], []]
    for i, ((key, sector, pred), cell) in enumerate(
        zip(rows, e.plan(seed), strict=True)
    ):
        label, _ = e.system(seed, i, cell)
        require(
            key == label["id"]
            and len(pred) == 2
            and sector in [40, 41, 53, 54, 55, 56],
            "scene",
        )
        for epoch, c, f in zip(pred[scene], counts, flags, strict=True):
            require(epoch is None or 0 <= epoch < label["period"], "phase")
            k = e.c.outcome(label, epoch)
            c[k] += 1
            if k == "correct":
                c[label["mode"]] += 1
                c["faint"] += int(label["faint"])
            f.append(k in ["wrong_phase", "null", "neighbor"])
    a, b = counts
    test = paired(*flags[::-1])
    ok = (
        test["p"] <= 0.01
        and all(b[k] >= a[k] for k in ["correct", "faint"])
        and all(b[k] <= a[k] for k in ["neighbor", "null", "wrong_phase"])
    )
    return dict(joint=a, guard=b, errors_removed=test, passed=ok)


def motion(seed, rows):
    require(len(rows) == m.N, "fields")
    counts = [Counter() for _ in range(2)]
    flags = [[], []]
    for i, row in enumerate(rows):
        require(row["id"] == e.c.base.key(seed, i, "sky-id").hex()[:24], "identity")
        v, off, flux, k = m.design(seed, i)
        x = off + np.array(row["anchor"])
        t = np.array(row["hours"])
        require(
            len(row["outputs"]) == 2 and len(t) >= 6 and np.all(np.diff(t) > 0), "row"
        )
        future = x + t[-2:, None] * v
        for j, pair in enumerate(row["outputs"]):
            for arm, guess in enumerate(pair):
                a = counts[arm]
                ok = False
                if guess:
                    require(
                        len(guess["tests"]) == 2
                        and 1 <= np.linalg.norm(guess["v"]) <= 8,
                        "velocity",
                    )
                    np.testing.assert_allclose(
                        guess["future"], guess["x"] + t[-2:, None] * guess["v"]
                    )
                    supported = min(guess["tests"]) >= 2
                    if j == k:
                        hit = (
                            np.linalg.norm(x - guess["x"]) <= 2
                            and np.linalg.norm(v - guess["v"]) <= 1
                        )
                        near = (
                            np.max(np.linalg.norm(future - guess["future"], axis=1))
                            <= 3
                        )
                        ok = bool(hit and supported and near)
                        a["candidate"] += 1
                        a["trajectory"] += int(hit)
                        a["verified"] += int(ok)
                        a["wrong"] += int(supported and not (hit and near))
                    else:
                        a["control_candidate"] += 1
                        a["control_survived"] += int(supported)
                if j == k:
                    flags[arm].append(ok)
    a, b = counts
    test = paired(*flags)
    ok = (
        test["p"] <= 0.01
        and test["wins"] - test["losses"] >= 4
        and all(b[k] <= a[k] for k in ["wrong", "control_survived"])
    )
    return dict(mask=a, gaia=b, gain=test, passed=ok)


def main(action):
    if action == "prepare":
        e.check()
        require(not (OUT / "seed.json").exists(), "seed exists")
        save(OUT / "seed.json", secrets.token_hex(32))
        return
    if action == "predict":
        predict(bytes.fromhex(verified("seed")))
        return
    require(action == "score", "command")
    rows = verified("binary", HERE)
    sky = verified("motion", HERE)
    seed = bytes.fromhex(verified("seed", HERE))
    b = {key: binary(seed, rows, i) for i, key in enumerate(e.trial.SCENES)}
    print(
        json.dumps(
            dict(
                fields=e.N,
                sky=m.N,
                binary=b,
                binary_pass=all(a["passed"] for a in b.values()),
                motion=motion(seed, sky),
                promoted=False,
            ),
            allow_nan=False,
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main(sys.argv[1])
