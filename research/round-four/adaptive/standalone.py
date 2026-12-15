"""Compare two separated-cycle votes on the same fixed clocks."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "round-three/blind"))
import estimator as base
import recurrence as ref


def votes(t, y, first, second):
    """Return two decisions without access to the other scenes or their labels."""
    p, h, w = first
    q, e, v = second
    sky = base.curve(t, y)
    primary = ref.later(sky, dict(period=p, epoch=h, width=w))
    safe = abs(base.phase(t, p, h)) > (w + base.D) / 2 + base.D
    clean = base.curve(t[safe], y[safe])
    full_noise, clean_noise = ref.noise(sky), ref.noise(clean)
    stats = {"separated": [], "guarded": []}
    for j in range(16):
        a = e + j * q / 16
        mid = ((t[0] + t[-1]) / 2 - a) / q
        raw = ref.events(sky, q, a, v, full_noise)
        use = abs(base.phase(a + q * raw.cycle, p, h)) > (w + v) / 2 + base.D
        separated = ref.Events(raw.cycle[use], raw.depth[use], raw.variance[use])
        stats["separated"].append(ref.evidence(separated, mid))
        z = ref.events(clean, q, a, v, clean_noise)
        keep = np.isin(z.cycle, separated.cycle)
        guarded = ref.Events(z.cycle[keep], z.depth[keep], z.variance[keep])
        stats["guarded"].append(ref.evidence(guarded, mid))

    result = {}
    for name, events in stats.items():
        rank = base.rank(events)
        result[name] = bool(
            primary["repeated"] and base.supported(events[0]) and rank and rank <= 2
        )
    return result
