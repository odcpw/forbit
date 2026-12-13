"""Look for independent extensions of existing three-point motion hypotheses."""

from collections import Counter
from datetime import datetime
import json

import numpy as np
from scipy.spatial import cKDTree


def snapshot(c):
    return [
        tuple(x)
        for x in c.execute("""SELECT feed,id,observed,ra,dec,companion,check_doc,quality
        FROM fresh_alerts ORDER BY feed,id""")
    ]


def extensions(rows):
    counts = Counter()
    results = []
    for feed in sorted({r[0] for r in rows}):
        items = {r[1]: r for r in rows if r[0] == feed}
        ids = list(items)
        index = {k: j for j, k in enumerate(ids)}
        groups = {tuple(sorted(json.loads(r[5]))) for r in items.values() if r[5]}
        hours = np.array(
            [datetime.fromisoformat(r[2]).timestamp() / 3600 for r in items.values()]
        )
        ra, dec = np.array([r[3:5] for r in items.values()]).T
        a, d = np.deg2rad([ra, dec])
        unit = np.column_stack(
            (np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d))
        )
        tree = cKDTree(unit)

        def status(k, items=items):
            check = items[k][6]
            if not check or not isinstance(json.loads(check).get("matches"), list):
                return "pending"
            return "matched" if json.loads(check)["matches"] else "empty"

        for group in sorted(groups):
            counts["groups"] += 1
            if len(set(group)) != 3 or any(k not in index for k in group):
                counts["invalid"] += 1
                continue
            states = [status(k) for k in group]
            if "matched" in states:
                counts["identified_or_nearby"] += 1
                continue
            counts["pending" if "pending" in states else "three_empty"] += 1
            if "empty" in states:
                counts["some_empty"] += 1
            idx = np.array([index[k] for k in group])
            h = hours[idx]
            anchor = idx[h.argmax()]

            def plane(j, anchor=anchor, ra=ra, dec=dec, d=d):
                return 3600 * np.column_stack(
                    (
                        ((ra[j] - ra[anchor] + 180) % 360 - 180) * np.cos(d[anchor]),
                        dec[j] - dec[anchor],
                    )
                )

            # All three detections set the short-arc model. Only a later, unseen
            # exposure can extend it. No refitting or changing the search radius.
            mat = np.column_stack((np.ones(3), h - h.max()))
            if np.min(np.diff(np.sort(h))) < 0.12 or np.ptp(h) > 4:
                continue
            line = np.linalg.lstsq(mat, plane(idx), rcond=None)[0]
            rate = float(np.linalg.norm(line[1]))
            rms = float(
                np.sqrt(np.mean(np.sum((plane(idx) - mat @ line) ** 2, axis=1)))
            )
            if not 3 <= rate <= 600 or rms > 1:
                continue
            j = np.array(tree.query_ball_point(unit[anchor], np.deg2rad(0.7)))
            j = j[(hours[j] >= h.max() + 0.12) & (hours[j] <= h.max() + 4)]
            if not len(j):
                continue
            err = np.linalg.norm(
                plane(j) - line[0] - (hours[j] - h.max())[:, None] * line[1], axis=1
            )
            options = [
                (ids[k], float(v))
                for k, v in zip(j, err)
                if v <= 2 and items[ids[k]][7] > 0
            ]
            if not options:
                continue
            counts["extended"] += 1
            results.append(
                dict(
                    feed=feed,
                    group=group,
                    checks=states,
                    rate=round(rate, 3),
                    rms=round(rms, 3),
                    additional=[
                        dict(id=k, error=round(v, 3), check=status(k))
                        for k, v in options
                    ],
                )
            )
    return dict(counts=counts, extensions=results)
