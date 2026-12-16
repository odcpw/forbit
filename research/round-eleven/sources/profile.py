"""Display only. Plot the native later data at the two preselected S05 phases."""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import itertools

from fourth import native
from secondary import load, require, run


def curves(folder):
    plan = load(folder / "plan.json")
    p, h, w = plan["clock"]
    edges = np.arange(-105, 106, 6)
    lines = []
    for s, k, name in plan["tasks"]:
        t, y, _ = native(folder / "fits" / name, s, k)
        phases = []
        for phase in [0, 0.5]:
            x = ((t - h - p * phase + p / 2) % p - p / 2) * 1440
            baseline = np.median(
                y[(abs(x) > 0.75 * w * 1440) & (abs(x) < 1.5 * w * 1440)]
            )
            binned = [
                np.median(y[(x >= a) & (x < b)]) - baseline
                for a, b in itertools.pairwise(edges)
            ]
            phases.append(binned)
        lines.append(phases)
    return (edges[1:] + edges[:-1]) / 2, np.asarray(lines)


def chart(x, y):
    require(y.shape == (8, 2, len(x)) and np.isfinite(y).all(), "incomplete bins")
    data = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="455" viewBox="0 0 1000 455" role="img">',
        "<title>Primary and half-phase dimming of S05 over eight later TESS visits</title>",
        '<rect width="1000" height="455" rx="12" fill="#101b2b"/>',
        '<g font-family="DejaVu Sans, sans-serif" fill="#dce9f4">',
    ]

    def label(x, y, s, size=14, anchor="start", color="#dce9f4"):
        data.append(
            f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" fill="{color}">{s}</text>'
        )

    label(39, 42, "S05    /    Light lost at the two predicted times", 23)
    label(
        39,
        71,
        "Eight later TESS visits     ·     Six-minute bins     ·     Same flux scale on both panels",
        15,
        color="#acc2d7",
    )
    # Flux in ppm, brighter upwards. Choose limits from all sector profiles.
    lo = min(-3000, np.floor(y.min() / 1000) * 1000)
    hi = max(1000, np.ceil(y.max() / 1000) * 1000)

    def py(value):
        return 129 + 222 * (hi - value) / (hi - lo)

    for i, (title, col) in enumerate(
        [("Primary", "#5be3da"), ("Half an orbit later", "#ffd37b")]
    ):
        x0 = 108 + i * 449

        def px(t, x0=x0):
            return x0 + (t + 105) * 393 / 210

        label(x0, 110, title, 18, color=col)
        for tick in np.arange(lo, hi + 1, 1000):
            v = py(tick)
            color = "#68809a" if tick == 0 else "#2a3d54"
            data.append(f'<path d="M{x0},{v:.1f}h393" stroke="{color}"/>')
            if i == 0:
                label(94, round(v) + 5, f"{tick:,.0f}", 13, "end", "#adbed1")
        for minute in [-90, -45, 0, 45, 90]:
            label(round(px(minute)), 377, str(minute), 13, "middle", "#adbed1")
        for j, row in enumerate([*y[:, i], np.median(y[:, i], axis=0)]):
            points = " ".join(
                f"{px(a):.1f},{py(b):.1f}" for a, b in zip(x, row, strict=True)
            )
            data.append(
                f'<polyline points="{points}" fill="none" stroke="{col}" stroke-width="{3.6 if j == 8 else 1.4}" opacity="{1 if j == 8 else 0.22}" stroke-linejoin="round"/>'
            )
    label(528, 404, "Minutes from predicted center", 14, "middle")
    label(
        39,
        435,
        "Vertical axis in parts per million. Thin lines show individual visits. Thick lines show the median.",
        14,
        color="#acc2d7",
    )
    return "\n".join([*data, "</g>", "</svg>", ""])


if __name__ == "__main__":
    root = Path(sys.argv[1])
    run(root, "verify", None)
    out = chart(*curves(root / "secondary"))
    path = HERE / "profile.svg"
    if path.exists():
        require(out == path.read_text(), "profile changed")
    else:
        path.write_text(out)
