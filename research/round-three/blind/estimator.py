"""Refit a second clock using only exposure support independent of the first."""

from types import SimpleNamespace
import numpy as np
import recurrence as ref

D = 1536.0 / 86400
ref.CADENCE = D


def phase(t, p, e):
    return (t - e + p / 2) % p - p / 2


def curve(t, y):
    return SimpleNamespace(t=t, flux=y, precision=np.full_like(t, 1e-6))


def supported(s):
    return bool(s.get("score", 0) >= 5 and s.get("both_halves") and s["positive"] >= 2)


def rank(stats):
    others = [z["score"] for z in stats[1:] if "score" in z and z["covered_halves"]]
    s = stats[0]
    if not s["covered_halves"] or "score" not in s or len(others) < 12:
        return None
    return 1 + sum(u >= s["score"] for u in others)


def measure(t, y, first, second):
    p, h, w = first
    q, e, v = second
    m = (t[0] + t[-1]) / 2
    whole = curve(t, y)
    # All arms see the same anchor. Only the secondary readout is tested.
    anchor = ref.later(whole, dict(period=p, epoch=h, width=w))
    distance = np.abs(phase(t, p, h))
    noise = ref.noise(whole)
    raw = []
    kept = []
    for j in range(16):
        a = e + j * q / 16
        z = ref.events(whole, q, a, v, noise)
        c = a + q * z.cycle
        use = np.abs(phase(c, p, h)) > (w + v) / 2 + D
        mid = (m - a) / q
        raw.append(ref.evidence(z, mid))
        kept.append(z.cycle[use])
        if j == 0:
            separated = ref.evidence(
                ref.Events(z.cycle[use], z.depth[use], z.variance[use]), mid
            )
    r = rank(raw)
    passed = bool(
        anchor["repeated"]
        and r
        and r <= 2
        and supported(raw[0])
        and supported(separated)
    )
    out = {
        "anchor": bool(anchor["repeated"]),
        "baseline": passed,
        "raw_depth_score": separated.get("score"),
        "separated_events": len(kept[0]),
    }
    # The admissible support depends on geometry, never on measured depth.
    for name, padding in [("nominal", 0.0), ("guarded", D)]:
        ok = distance > (w + D) / 2 + padding
        clean = curve(t[ok], y[ok])
        scatter = ref.noise(clean)
        stats = []
        for j, cycles in enumerate(kept):
            a = e + j * q / 16
            z = ref.events(clean, q, a, v, scatter)
            use = np.isin(z.cycle, cycles)
            s = ref.evidence(
                ref.Events(z.cycle[use], z.depth[use], z.variance[use]), (m - a) / q
            )
            stats.append(s)
        r = rank(stats)
        s = stats[0]
        out[name] = dict(
            passed=bool(passed and supported(s) and r and r <= 2),
            events=s["events"],
            rank=r,
            score=s.get("score"),
            removed=int(sum(~ok)),
        )
    return out
